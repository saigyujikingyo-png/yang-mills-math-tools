# 原 Wilson 短时热迹和任意精确报告的必要熵

取 [DYNAMICS §2](DYNAMICS.md) 的固定格平稳真空，空间边长先固定在物理单位中，\(V\) 为一张片的原顶点数。记 \(\tau_0,\tau\) 为整数格步数，物理长度各乘 \(\varepsilon\)。本页不使用正的统一物理质量。由 [FRAME (550)–(556)](FRAME.md)，有与格距及这些步数无关的 \(c,C>0\) 使
\[
 \boxed{\quad
  1\le \tau_0\le c\sqrt\beta\,\ell^{-6},\quad \tau\ge\tau_0
     \quad\Longrightarrow\quad
  S(2\tau\varepsilon)
       \ \ge\ I_\infty(X_0;X_{\tau\varepsilon})
       \ \ge\ c\,\frac{V}{\tau_0^3}\,e^{-C\tau/\tau_0}.
 \quad}                                                            \tag{557}
\]
左侧 \(S(v)=\log\operatorname{Tr}P_v\) 采用 [PRESSURE](PRESSURE.md) 的真空归一。中项只涉及两张原群空间片，实际测试均可取规范不变。上端 \(I_\infty\le S(2\tau\varepsilon)\) 由联合密度比对数的 Jensen，因 \(P_{\tau\varepsilon}\) 在平稳 \(L^2\) 的 Hilbert–Schmidt 范数平方恰为 \(\operatorname{Tr}P_{2\tau\varepsilon}\)。

## 1　许多正交的散度自由方向

固定稍后取大的数值常数 \(K_0\)，令
\[
           n=\lceil K_0\tau_0\rceil,\qquad
           k=\lceil C_2\ell\rceil,\qquad
           L=\lceil C_3 k n\rceil .
\]
\(C_2\) 和 [FRAME](FRAME.md) 一致，\(C_3\) 充分大，最后将 (557) 的上限常数 \(c\) 取小以满足 (551)。两张时间片 \(0,\tau_0\) 落在同一四维辅助盒的固定比例内层。空间上放置至少 \(cV/L^3\) 个互隔两步以上的这样的四维盒，使用相同时间区间。每个内层三维中心胞 \(D_*\) 内放置至少 \(C_4 k^3\) 个边长 \(n\) 的三维小胞，留出固定宽的间隙。\(C_4\) 预先选大，由 \(C_3\) 支付。

在每个小胞取一根实边权 \(v\)，满足
\[
       d_s^*v=0,\qquad \|v\|_2=1,\qquad
         \|\nabla v\|_2\le C/n,\qquad \|v\|_\infty\le C n^{-3/2}.
\]
例如取一份固定的单位立方体内紧支撑光滑函数作 \(12\) 向面权，按基点除以 \(n\) 后取值，再取面差的伴随并归一。原函数在方向一有非零偏导。归一前二范数按 Riemann 和为 \(\asymp\sqrt n\)，一阶差上端来自连续二阶导数，\(K_0\) 可先大于使这些上端生效的固定下限。不同小胞的边权连同固定步邻域互不相交。因此它们的任一二范数为一的线性组合仍满足所列界。

要求每种边方向上权的基点分布消去全部三元总次 \(<k\) 的多项式，至多 \(3\binom{k+2}3\) 个实线性条件。取满足条件的空间的一组实正交归一基 \(w_i\)。每个大盒中可取 \(\asymp k^3\) 根，所有盒合计
\[
                        N\asymp V/n^3\asymp V/\tau_0^3 .           \tag{558}
\]
每个盒中的所有方向共用同一份四维固定墙框架，且两时间片上的 \(w_i\) 完全相同。以下将各方向按任意确定顺序编号。

## 2　给定先前振幅后仍有涨落

在原场的辅助四维盒内，给定外边按确定规则选小外框架。若可取完整开切片代表 \(A\) 则以此定义
\[
  G_i=|w_i\cdot A_0|,\qquad
  U_i(X_s)=|w_i\cdot F(X_s)|,\qquad
      \sigma=\sqrt{n/\beta}.
\]
\(A_0\) 指四维代表在第 0 张片的限制。\(s\) 在此可为 \(0,\tau_0\varepsilon\)，\(F\) 是 [FRAME §1](FRAME.md) 中用该片原边自身产生的三维 Coulomb 代表。无相应小代表时该标量取零。\(G_i\) 用于证明，不要求可由 \(X_0\) 单独计算。\(U_i\) 是实际原片读数。

对任一关于 \(G_{<i}\) 的可测预测值 \(r\)，有
\[
                \Pr\{|G_i-r|\le z\sigma\}
                           \le C z+Ce^{-c\ell^2},\qquad z>0 .      \tag{559}
\]
证明固定第 \(i\) 根所在盒以外的全部原边。其他盒的框架和代表均不变。按 [FRAME](FRAME.md) 去掉合格墙或内场裕度的例外，**仅按本盒边缘**付 \(Ce^{-c\ell^2}\)。在合格墙的完整开切片中，沿任一单位基颜色 \(T\) 作四维变化
\[
      Y_j(x,m)=\eta(m) w_{i,j}(x) T\quad(1\le j\le 3),\qquad
      Y_4=0 .
\]
\(\eta(0)=1\)，取支撑在 \([-n,n]\) 的三角序列，邻差至多 \(1/n\)。由于空间散度为零，\(Y\in\mathcal H\)，且
\(\|Y\|_d^2\le C/n,\ \|Y\|_\infty\le Cn^{-3/2}\)。令
\(q=\langle T,w_i\cdot A_0\rangle\)，则 \(A=A_\perp+qY\) 中 \(A_\perp\) 固定时，\(q\) 即该实坐标。由于正交性，同盒其他方向的全部振幅 \(G_j\) 及本方向其他颜色不变。这一坐标换元的 Jacobian 为常数。

给定 \(A_\perp\) 后，\(q\) 在切片允许区间的密度正比于 \(e^{-\Phi(A_\perp+qY)}\)。任一满足 \(\|A\|_\infty\le a/1000\) 的 \(q\)，其左右各 \(\sigma\) 均仍在开切片，因为 \(\sigma\|Y\|_\infty\le C/(n\sqrt\beta)\ll a\)。由 (264) 整个区间 \(\partial_q^2\Phi\le C\beta/n=C/\sigma^2\)。在 \([q-\sigma,q+\sigma]\) 上积分 Taylor 下界，线性项按对称 Jensen 去掉，归一密度在此 \(q\) 处至多 \(C/\sigma\)。这个论证只在待估事件的内场部分求密度上端，未把条件律限制在较小球上重新归一。

若 \(g=\dim G\)，某个颜色的 \(|q|\ge G_i/\sqrt g\)。固定这一颜色及符号，在其占优区间上 \(q\mapsto G_i\) 的导数模至少 \(1/\sqrt g\)，原点单点可略。给定 \(A_\perp\) 已固定 \(r\)，球壳事件在这一支上的长度至多 \(2\sqrt g\,z\sigma\)。按 \(2g\) 种可能相加、对条件变量积分，再放回本盒例外，即 (559)。这里的条件化没有改变其他盒的真实外框架。

## 3　真实片上的近时匹配

在合格墙上，(556) 使 \(U_i(X_0)-G_i\) 在完整切片下的均方为 \(o(\sigma^2)\)。另一片同样成立。四维计算坐标内的向量差又满足
\[
     E_\mu|w_i\cdot(A_0-A_{\tau_0})|^2
                               \le C\tau_0/\beta+o(\sigma^2).
\]
确实，任一四维方向 \(X\in\mathcal H\) 的这个线性差至多
\(\sqrt{\tau_0}\,\|\nabla X\|_2=\sqrt{\tau_0}\,\|X\|_d\)，用 (392) 得方差。均值用 (556) 第一行。于是对每个 \(|\rho|\le1\)、\(\operatorname{Lip}\rho\le C_5/\sigma\) 的实函数，用三角平方和，合格墙外及开片外直接用有界性，
\[
 \begin{split}
     E|\rho(G_i)-\rho(U_i(X_0))|^2&=o(1),\\
  E|\rho(U_i(X_0))-\rho(U_i(X_{\tau_0\varepsilon}))|^2
                          &\le C_6\tau_0/n+o(1).
 \end{split}                                                       \tag{560}
\]
这里和以下所有 \(o(1)\) 对准许的 \(\tau_0\) 一致，\(C_6\) 可依赖固定 \(C_5\)，与 \(K_0\) 无关。各盒只在自身两片的内层使用，没有对指数多的原盒求好事件的交集。

## 4　鞅差及谱延拓

对每根 \(i\)，存在确定的 \(\rho_i\) 满足 (560) 的同一上端，并有
\[
        H_i=\rho_i(G_i)-E[\rho_i(G_i)\mid G_{<i}],\qquad
                  E H_i^2\ge c_1>0 .
\]
证明给定 \(G_{<i}\) 后取独立同律的 \(\widetilde G_i\)。(559) 也允许给定过去后独立随机的预测值，因为可用独立均匀数实现并逐值积分。固定小 \(z>0\) 得 \(\Pr(|G_i-\widetilde G_i|>z\sigma)\ge1/2\)。将 \(1-\cos(\lambda(G_i-\widetilde G_i))\) 在 \([0,2/(z\sigma)]\) 均匀积分，在该事件上至少为 \(1/2\)。其期望等于 \(\cos(\lambda G_i)\)、\(\sin(\lambda G_i)\) 两个条件方差的期望之和。故可选择一个频率及正弦或余弦，取 \(C_5=2/z\) 即可。这里用同一真实场的条件分布定义鞅差，未要求 \(G_i\) 彼此独立。

取投影 \(h_i(X_0)=E[H_i\mid X_0]\)，实际片上 \(f_i(X_0)=\rho_i(U_i(X_0))\)。有 \(|h_i|\le2,\ E h_i=0,\ |f_i|\le1\)，且
\[
 \begin{split}
    E_\mu \exp\{\textstyle\sum_i u_i h_i(X_0)\}
                          &\le \exp(2\textstyle\sum_i u_i^2),\\
   \langle h_i,P_{\tau_0\varepsilon} f_i\rangle&\ge c_1/2 .
 \end{split}                                                       \tag{561}
\]
此处 \(E_\mu\) 指平稳原片概率 \(\psi^2 dx\)。第一式先用条件 Jensen 返回 \(H_i\)，再逐次在 \(G_{<i}\) 条件下用区间 \([-2,2]\) 上的凸弦及 \(\cosh(2u)\le e^{2u^2}\)。第二式先用
\(\langle h_i,f_i\rangle=E[H_i f_i]\ge E H_i^2-o(1)\)，再用
\(\|(I-P_{\tau_0\varepsilon}) f_i\|_2\le\|f_i(X_0)-f_i(X_{\tau_0\varepsilon})\|_2\)。
由 (560) 可先选 \(K_0\) 大再取格距小，使损失至多 \(c_1/2\)。这里不能将与未来共用原箱的 \(H_i\) 直接当成平稳 Markov 片函数。先按 \(X_0\) 投影正是为了在这一步使用真实半群。

由自伴性及 \(\|f_i\|_2\le1\)，
\(\langle h_i,P_{2\tau_0\varepsilon} h_i\rangle\ge c_1^2/4\)。在 \(h_i\) 的单位谱概率上对 \(x^{\tau/(2\tau_0)}\) 用 Jensen，若 \(\tau\ge2\tau_0\)，得到
\[
         \langle h_i,P_{\tau\varepsilon}h_i\rangle
                        \ge c_2 e^{-C_7\tau/\tau_0}.               \tag{562}
\]
这里 \(\|h_i\|_2^2\) 介于 \(c_1^2/4\) 和 4 之间，零谱也计入。其余 \(\tau\) 用正谱单调性。若需要规范不变的 \(h_i\)，先将它们再投影到空间片规范不变子空间。第一式 (561) 由 Jensen 保持，第二式因 \(P_t f_i\) 规范不变而保持。

## 5　联立所有方向

在两张独立平稳片 \(x,x'\) 上，用 (561) 第一行给
\[
  \log E_{\mu\otimes\mu}
              \exp\{\lambda\textstyle\sum_i h_i(x)h_i(x')\}
                     \le 8\lambda^2 N .
\]
在真实相隔 \(\tau\) 步的两片上，由 (562) 该指数内部的期望至少为
\(\lambda c_2 N e^{-C_7\tau/\tau_0}\)，\(\lambda\ge0\)。对数密度比的 Jensen，等价于 KL 的试验下界，给
\[
        I_\infty(X_0;X_{\tau\varepsilon})
            \ge N(\lambda c_2 e^{-C_7\tau/\tau_0}-8\lambda^2).
\]
优化 \(\lambda\) 并用 (558)，即得 (557)。此处在独立积律下只要求第二份片与第一份片独立，一张片内的所有检验仍可相关。

## 6　对精确重生和物理时间的限制

任何可数 \(Y\) 只要满足 \(X_0\perp X_{\tau\varepsilon}\mid Y\)，就有
\[
 H(Y)\ge c (V/\tau_0^3)e^{-C\tau/\tau_0}.
                                                                    \tag{563}
\]
特别可取 (528) 的任一半宽为 \(\tau\) 步的精确报告，在同一平稳原场上实施。若只证明普通圆的熵界，但它对任意长圆统一并且采用相同局部核，仍可经 [DYNAMICS §2](DYNAMICS.md) 的极限使用此下端。对半宽小于一张短圆周长四分之一的普通圆报告亦可直接用 [PRESSURE (547)](PRESSURE.md) 和 (557)，此时 (557) 的 \(\tau\) 取短圆半周的步数。

取 \(\tau_0\) 为 \(\tau\) 与 \(\lfloor c\sqrt\beta\,\ell^{-6}\rfloor\) 中较小者。若 \(\tau=o(\beta^{3/2}\ell^{-6})\)，则在固定物理空间，(563) 至少为 \(\varepsilon^{-3+o(1)}\)，意为 \(\liminf\log H(Y)/\log(1/\varepsilon)\ge3\)。这包含 (520) 的原带宽，也排除了此范围内以任意中间变量和无偏辅助变量实现**正概率解码核**而又把整个报告的平均熵压到有限物理量级。若另有未计入的共享信息，须把其与远端的实际相关性一同计算。对有符号的估计量或只保住有限类低能读数的近似重生，(563) 并不自动适用。

若 \(\tau\varepsilon\) 固定为正，(557) 右端趋零。因而本页说明真实短带中的高频数目，并未证明无隙，也未推出正的物理质量下端。
