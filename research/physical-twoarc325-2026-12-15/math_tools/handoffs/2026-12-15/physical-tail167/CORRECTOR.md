# 第 167 轮　原作用 Hessian 的局部校正与可逆运动

2026-12-17，式号 TC。取 [TA1](README.md) 同一精确梯度 \(b=T^k H_1^k b_s\)。使用 [IR6](../physical-inner167/README.md) 在内尺度的估计。本页从 TA2、TA14 出发，**不需要时间平均，也不用 TI 的高频等式**。所有 \(\nabla\) 都是配置联络。\(H=\nabla b\)，\(B=\nabla^2 S\)，\(Z_S=dS\)，\(d_0=-D\)。下文 TC18、21 将平方费用进一步压到 \(O(\beta^{-3/2})\)。先说明如何只用原 Wilson 格场附近的量构造一个线性算子。

## 1　局部矩阵

定义 \(C=B+d_0d_0^*\)。它与 \(A\) 的差为 TA8 同一有限带宽的 \(\mathcal R\)。对任意配置一形式值 \(v\)，令
\[
 J(v)z=-\tfrac12\big([v_i(x),z_x+T_i z(x)]\big)_{x,i},\qquad
 N(v)=J(v)d_0^*,\qquad \mathcal B(v)w=(\nabla_w B)v ,
\]
其中 \(z\) 是顶点场，\(w\) 是边场。定义
\[
 V(v)=\tfrac12\big(N(v)-N(v)^\top+\mathcal B(v)\big),\qquad
       \boxed{\quad M_U v=C^2 v-V(v)Z_S .\quad}                 \tag{TC1}
\]
逐项只读有界邻域，系数为光滑的点规等变函数，和 \(v\) 的导数无关。\(M_U\) 一般不对称。非负的速度型取 \(M_U^*M_U\)，即从独立动量到速度的矩阵用 \(M_U^*\)。

本页的主估计是
\[
 \boxed{\qquad
       \beta\|M_U b\|^2\le C_k\beta^{-1/3},\qquad
       \|C H+V(b)-N(b)\|^2\le C_k\beta^{-1/6}.
 \qquad}                                                        \tag{TC2}
\]
其中同一符号 \(C_k\) 表示界常数，区别于矩阵 \(C\)。还保留 \(k+1\) 的同阶界，因而也可在 TC2 的每个标量坐标平方内先取 \(s\) 的上确界。实际运动用一份固定时刻的表。

记 \(s_i,a_i,r,t_i,w,K\) 如 TA17，局部取平坦值并将邻近 \(v\) 搬回后换成常向量。\(C\) 符号为 \(rI\)，\(B\) 为 \(K\)，\(N(v)\) 为 \(t s^\top\)，\(V(v)\) 为
\[
                     V_0=w I-st^\top,\qquad V_0 K=r V_0 .       \tag{TC3}
\]
第二式来自 \(V_0s=0\)。可见 \(C V(v)-V(v) B\) 在平坦常系数下恰为零。计及真实场有
\[
             \|C V(b)-V(b)B\|\le C'(\|m b\|+\|D b\|).            \tag{TC4}
\]
只需将每个矩阵元的整个固定邻域在树规置一，在带 \(b\) 的项上用局部光滑性与格差望远镜求和。大角处仍可用 \(C'm\) 支付。以下所有 \(m_e\) 的邻域半径一开始就选到足够大。

## 2　两个精确微分

令
\[
 U=C b=B b,\qquad Z=C H+V(b)-N(b),\qquad Y=C U-V(b)Z_S=M_U b .
\]
利用 \(H^\top=H\)、\(H d_0=J(b)\) 有 \(d_0d_0^*H=N(b)^\top\)。故
\[
 \boxed{\quad
 \nabla U=B H+\mathcal B(b)=Z+V(b),\qquad
 \nabla Y=C Z+E,\quad
 E=(\nabla C)U+C V(b)-V(b) B-(\nabla V(b))Z_S .
 \quad}                                                         \tag{TC5}
\]
最后一项按 \(((\nabla V(b))Z_S)a=(\nabla_a V(b))Z_S\) 读。全 \(Z\) 只在证明中出现，不进入 TC1 的运行。由 TA2、3、7、10、14 和 TC4，
\[
 \|U\|+\|Y\|\le C'/\sqrt\beta,\quad
 \|\nabla U\|+\|Z\|\le C',\qquad
                         \|E\|\le C'\beta^{-1/4}.               \tag{TC6}
\]
确实 \(C H=A H+\mathcal R H\)，其中 \(\|A H\|\le4\|D H\|\)，\(\|\mathcal R H\|\le C'\|\sqrt m H\|\)。在 \(\nabla V\) 微分 \(b\) 的项上需检查力与 \(H\) 的乘积。设 \(g\) 为输出边 \(e\) 的任一固定偏移。用单位右不变向量沿 \(g\) 在原律分部，再以 Young 吸收，得
\[
 E_\rho\sum_e |(Z_S)_g|^2 |H_e|^2
       \le C'\big(\beta^{-1}\|H\|^2+\beta^{-2}\|\nabla H\|^2\big)
       \le C'\beta^{-1/2}.                                     \tag{TC7}
\]
因为 \(Z_S\) 的一阶导数有界，而 \(|H_e|^2\) 的导数用联络即为两倍配对。右移标架中单同边的旋转是反对称的，输入已取全范数。每个 \(E\) 中的项都可用固定个这样的偏移或 TA7 支付。

## 3　联合平方

用 \(C b=-\mathscr L b+H_1 b-2 b/\beta\) 和 \(Y\) 的定义，向 \(Y\) 配对并乘 \(\beta\)。记 \(y=\sqrt\beta\|Y\|\)，\(z=\|Z\|\)。则
\[
 \begin{split}
 y^2&=-\langle\nabla Y,C H+V(b)\rangle+
                 O_k(\beta^{-1/4} y)\\
    &=-\langle Z,C Z\rangle+
                 O_k\bigl(\beta^{-1/4}(y+z)\bigr).             \tag{TC8}
 \end{split}
\]
第一步中 \(H_1 b\) 和 Ricci 的误差为 \(C_k(\sqrt\beta/T+\beta^{-1/2})y\)。分部 \(\mathscr L b\) 后，导数落在 \(C\) 上花 \(C'\|Y\|\|H\|\)。分部 \(Z_S\) 时用右不变单位标架，导数落到 \(V(b)\) 和标架的总费用至多 \(C'\|Y\|(\|b\|+\|H\|)\)，因为被迹掉的输入仅在固定邻域。第二步中 \(C H+V(b)=Z+N(b)\)。对 \(N(b)\) **不作绝对 Hessian 估计**。向量 \(Y\) 点规等变，故 \((\nabla Y)d_0=J(Y)\)，从而
\[
          \langle\nabla Y,N(b)\rangle=\langle J(Y),J(b)\rangle
                         =O(\|Y\|\|b\|).
\]
余下用 TC5–6。这里同一 \(V(b)\) 在一个微分中出现正号，另一个微分中与 \(V(b)B\) 配对。把它换成单独的三阶张量不会有 TC8。

### 3.1　从原负方向到矩阵的负部分

设 \(l=l_0\asymp\beta^{1/4}\) 取足够小的固定倍数。用 \(\mathcal A\) 表示所有 \(E_{4l}(x)\ge\alpha\) 的格点。取两个仅用于空间型的乘子 \(\chi,\psi\)，\(\chi^2+\psi^2=1\)。以到 \(\mathcal A\) 的距离从 \(l\) 到 \(2l\) 的线性角度 \(0\to\pi/2\) 分别取正弦、余弦。空集时取 \(\chi=1\)。空间差至多 \(C'/l\)，对这两个乘子不作配置求导。

在 \(\psi>0\) 附近，由 IR3、7
\[
              \|\psi Z\|^2\le C_k\beta^{-1/5}\log\beta .           \tag{TC9}
\]
因为 \(Z\) 为 \(C H\) 加上有限邻域内 \(b\) 的光滑线性函数，IR7 对整个输入行的二范数给出上端，半径可预加固定步。为使 \(C\) 的负谱在此再省一次幂，取
\[
 \sigma=C_0\beta^{-1/5},\quad
     m'_e=(-\lambda_{\min}(B[K_R(e)]))_+,\qquad
                R=\lceil C'/\sqrt{\sigma}\rceil .
\]
沿 [IR45](../physical-inner167/README.md) 的平方分割，\(C\ge B\ge-C'\sigma I-\operatorname{diag}(m'_e I)\)。给出
\[
          \|\mathbf1_{\{m'\ge\sigma\}}Z\|^2\le C_{k,n}\beta^{-n}
                        \quad\text{对每个固定 }n.               \tag{TC10}
\]
事实上在包含固定邻域的稍大块，以从 \(\sigma/2\) 到 \(\sigma\) 的坡取 \(\zeta\) 和 IR6，预先放大 \(C_0\)。局部最小根是 Lipschitz，因矩阵每行非零块数有界且一阶导数有界，配置梯度范数至多多项式。于是 \(\|\zeta b\|\) 和 \(\|(d\zeta)b\|\) 都小于任何固定负幂。TA12 的同一次分部给 \(\|\zeta H\|\) 也是如此。逐根扩大邻域时只需有界多个固定偏移。配合 TC9，
\[
           \langle\psi Z,C\psi Z\rangle\ge
                            -C_k\beta^{-2/5}\log\beta .           \tag{TC11}
\]
这是在整个作用 Hessian 的主块上作的负方向估计。单个面的负项不会自行满足该式。

### 3.2　好盒的空间差

令 \(d=\|D(\chi Z)\|\)。在支撑 \(\chi>0\) 的邻域用 TA6 并逐盒收 \(2,4,4\) 次幂，得
\[
 \|\sqrt m\,\chi Z\|^2
       \le C'\sqrt\alpha(d^2+l^{-2}z^2),\qquad
 \langle\chi Z,C\chi Z\rangle\ge \tfrac12d^2-C'l^{-2}z^2 .
\]
确实每一触及支撑的小盒有中心位于支撑上，故有界格步扩张后的总作用至多 \(\alpha\)。由 TC11 及空间平方分割，非对角块误差为 \(C'l^{-2}z^2\)，故
\[
       \langle Z,C Z\rangle\ge \tfrac12 d^2
                   -C_k(\beta^{-1/2}+\beta^{-2/5}\log\beta).
                                                                    \tag{TC12}
\]
接着把 \(z^2\) 回收到 \(d\)。在 \(\|\chi Z\|^2\) 的第二个因子用 \(Z=A H+\mathcal R H+V(b)-N(b)\)。
第一项将一条 \(D\) 移至 \(\chi^2 Z\)，按 TA10 至多 \(C_k(d+l^{-1}z)\)。第二项按有限邻域、有界交叠、\(\|\sqrt m H\|\le C_k\) 和刚证的第一式，同样至多 \(C_k(d+l^{-1}z)\)。最后两项用固定输入输出偏移和整格 Sobolev，如 TA13，将 \(\chi Z\) 在该带内的二范数控为 \(C'(d+L^{-1}z)\)。故由 TC9，
\[
 z^2\le C_k\big(d+l^{-1}z+\beta^{-1/5}\log\beta\big),\qquad
             z^4\le C_k(d^2+\beta^{-2/5}\log^2\beta).            \tag{TC13}
\]
代回 TC8、12 得
\[
        y^2+c z^4\le C_k\{\beta^{-1/4}(y+z)
                                +\beta^{-2/5}\log^2\beta\}.
\]
分别用二次和四次 Young 吸收，得 \(y^2+z^4\le C_k\beta^{-1/3}\)，即 TC2。这里 \(\beta^{-2/5}\log^2\beta=o(\beta^{-1/3})\)，截根或体积中没有未计的表长。

## 4　未校正的二阶矩阵确有首项

由 TA19 的第一式和 TC1–4，
\[
 \beta\|C^2 b\|^2=c_B\|b\|^2+o(1),\qquad
    c_B=8\int\left\{r^2 a_1^2+2r\sin^2\theta_1\right\}
                  d\bar\theta .                                \tag{TC14}
\]
其中 \(a_1=\cos(\theta_1/2)\)，因 \(V_0 K=r V_0\)，只用含 \(V_0\) 的平方。积分中置换四轴，\(r=8-2\sum_i\cos\theta_i\)，故 \(\int r^2=72,\ \int r^2\cos\theta_1=-16,\ \int r\sin^2\theta_1=4\)，得 \(c_B=288\)。对任一固定实数 \(a\)，
\[
       \beta\|C^2 b-a V(b) Z_S\|^2
                 =288(1-a)^2\|b\|^2+o(1) .                      \tag{TC15}
\]
因此在总梯度质量有正下端时，有界系数中要把这项降至小量，系数须趋于一。这里算的是配置上原权范数，未将 \(b\) 看成与力独立。

## 5　运行时间的条件下端

令 \(Z_*=X L^2\)，\(g=(\sqrt{w_j})_{j\ge1}\)，\(\tilde g_j=\phi(e^{-TH_0}g_j)\) 由 [RI30](../physical-rings166/README.md) 的同一截断取得。梯度乘子 \(\phi'\) 按列固定，与空间矩阵可交换。以下为三套可逐场使用的速度型 \(P\) 与计费因子 \(a_P\)，可取凸组合。

| \(P\) 的上端 | \(a_P\) | 依据 |
|---|---|---|
| \(A^2\) 或 \(C^4\) | \(\beta^{-1}\) | TA10、TC6 |
| \(M_U^*M_U\) | \(\beta^{-4/3}\) | TC2 |
| \(B\mathbf1_{{\cal B}_R} B\) | \(\beta^{-6/5}\log\beta\) | IR7 |

表末项仅断言 \(B\mathbf1_{{\cal B}_R}B\)，坏根在作用 Hessian 行和**形成之后**选取，半径范围按 IR7。由上式
\[
 \frac1\beta E_\rho\sum_j\langle d\tilde g_j,P d\tilde g_j\rangle
                 \le C a_P/Z_* .
\]
取平衡、绝对连续的运动，令
\[
  \beta E[v_s v_s^\top\mid U_s]\preceq c_s I+d_s P,\qquad
    \omega^2=\left(\int_0^{t_{\rm run}}
                           \sqrt{c_s+a_P d_s}\,ds\right)^2 .
\]
沿轨道 Minkowski 及 [SU35–37](../physical-screen165/README.md) 给定同一可逆整步重复 \(k'\) 次，若 \(\omega^2\le c Z_*\)，则真首末片对标签的匹配率满足
\[
        P_{\rm same}\le X^{-\tau}
        \quad\Longrightarrow\quad k'\omega^2\ge c_\tau Z_*\log X
                      \qquad(\tau>0\text{ 固定}).                \tag{TC16}
\]
使用 [SU38](../physical-screen165/README.md) 取速度矩阵 \(M_U^*\) 并另附 \(\beta^{-2/3}I\) 的独立动量，方程中的动量力保留整份散度。矩阵光滑，动量反转给可逆性，位置条件总协方差乘 \(\beta\) 恰为 \(M_U^*M_U+\beta^{-4/3}I\)。每个有限格上满秩，故
\[
  t_{\rm run}^2\le c\beta^{4/3} Z_*,\quad P_{\rm same}\le X^{-\tau}
      \quad\Longrightarrow\quad
          k' t_{\rm run}^2\ge c_\tau \beta^{4/3} X L^2\log X .   \tag{TC17}
\]
同一矩阵的速度在平衡下没有整体缩小至零。确实局部 \(C^2\) 的平坦符号为 \(r^2 I\)，每个出边方向有三个实色。只要固定邻域的面价趋零，单位体积 \(\operatorname{tr} M_U^*M_U\) 的期望趋于 \(12\int r^4d\bar\theta>0\)。该原律局部事实由限制全边至 \(\beta^{-1/2}\) 球给 \(-\log Z\le C L^4\log\beta\)，再用 \(\beta E_\rho S\le-\log Z\)、平移对称和有界收敛得到。上式的限制是这种特定运动对公共标签的传播速度。没有由此得到任意运动的慢混合或物理传递能隙。

## 6　多乘一次局部矩阵

同一时刻还能改进 TC2。用局部矩阵的有限次幂控制两项误差，无需求热核逆。令 \(C_+,C_-\) 为逐场逐列的正部与负部，\(C=C_+-C_-\)。本节在前面已经证明的 TC2 上继续，得到
\[
 \boxed{\quad\beta\|C M_U b\|^2+
              \||\bar C|^{3/2} Z\|^2\le C_k\beta^{-1/2}.\quad}       \tag{TC18}
\]
首先对每一有限偏移 \(h\) 以及任意逐场分量 \(v\) 有
\[
 \| (C^p v)_e\|_{2}\le C_p\sum_{|h|\le R_p}\|v_{e+h}\|_2
\]
对预定整数 \(p\ge0\) 成立，色向记在偏移中。由 TC10 和 IR6，对 \(j=0,1\)
\[
 \langle C^j Z,C\,C^j Z\rangle\ge
                   -C'\sigma\|C^j Z\|^2-O_n(\beta^{-n}).
\]
要控制三次负部，不能把这个型界直接当作逐场谱界。以下给出所需的局部化。令
\(C'=C+\operatorname{diag}(m'_e I)\)，此处 \(C'\) 专指修正矩阵，按 TC10 上方的谱界 \(C'\succeq-c\sigma I\)。用截断 \(\bar C=C+\operatorname{diag}((m'_e-\sigma)_+I)\) 亦有 \(\bar C\succeq-(c+1)\sigma I\)。因 TC10、IR6 对固定邻域的任意扩张成立，
\[
           \|(C^j-\bar C^j)Z\|=O_{j,n}(\beta^{-n})
                    \qquad (j\text{ 固定}) .                      \tag{TC19}
\]
所以只需在先配对的固定多项式中作替换。由 \(\bar C\) 的逐场谱界及 TC6，
\[
 \langle Z,C^3 Z\rangle\ge\||\bar C|^{3/2} Z\|^2
              -C_k\beta^{-3/5},\qquad
 \|C^2 Z\|\le C_k\||\bar C|^{3/2}Z\|+O_n(\beta^{-n}) .
 \tag{TC20}
\]
第一式中三次负谱与绝对值之差至多 \(2(c+1)^3\sigma^3\|Z\|^2\)。\(\bar C\) 只用于证明，未放入速度矩阵或配置微分。

最后把 TC8 的试场 \(Y\) 换成 \(C^2Y\)。置 \(y_1=\sqrt\beta\|CY\|\)。整式中误差上端为 \(C_k\beta^{-1/4} y_1\)，因为 \(\|C^2Y\|\le C'\|CY\|\)，且处理 \(N(b)\) 时 \(C^2Y\) 仍点规等变。再用 TC5 得
\[
 \begin{split}
 y_1^2+\langle Z,C^3 Z\rangle
      &=-\langle C^2 Z,E\rangle-\langle Z,(\nabla C^2)Y\rangle
                           +O_k(\beta^{-1/4}y_1).
 \end{split}
\]
局部矩阵给 \(\|(\nabla C^2)Y\|\le C'\|Y\|\)。第一项至多
\(C_k\beta^{-1/4}\|C^2 Z\|\)，第二项至多 \(C_k\beta^{-1/2}\)。应用 TC20 和 Young，得 TC18。

因此 TC16 在 \(P=M_U^* C^2 M_U\) 下可取 \(a_P=\beta^{-3/2}\)。速度矩阵取 \(M_U^* C\)，另附 \(\beta^{-3/4}I\)，仍属同一局部光滑方程。条件协方差乘 \(\beta\) 的单位体积平均迹趋于 \(12\int r^6d\bar\theta>0\)，同时
\[
  t_{\rm run}^2\le c\beta^{3/2} Z_*,\quad P_{\rm same}\le X^{-\tau}
      \quad\Longrightarrow\quad
          k' t_{\rm run}^2\ge c_\tau \beta^{3/2} X L^2\log X .   \tag{TC21}
\]
只把 \(C\) 的一阶显式校正用于这一特定速度矩阵，未从任意滤波推通用加速极限。
