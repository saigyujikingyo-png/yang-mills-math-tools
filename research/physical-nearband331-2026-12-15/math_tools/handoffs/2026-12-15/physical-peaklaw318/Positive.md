# 两次利用正性，把二维密度上端提高到弱 \(L^3\)

2026-12-31。接 [Joint J1–14](Joint.md)。固定任意 \(\tau\ge1\)，令 \(\rho\) 为扣掉所有点和全部线质量后的**正测度**，记其二维密度为 \(f\)。下文证明
\[
       |\{(R,V):f(R,V)>\lambda\}|\le C_\tau\lambda^{-3}
                    \quad(\lambda>0),\qquad
             f\in L^p(\mathbb R^2)\quad (1\le p<3).               \tag{P1}
\]
其中绝对值为二维 Lebesgue 测度。最重要的是在每个联合点周围作两次不同的实缩放。一次保留 \(t/u^2\)，另一次保留 \(t/u\)。每次的首阶候选项都会变号，而正测度的分布极限不能变号。本文的正性只指 \(\rho\ge0\)，不要求 \(\widehat\rho\) 在所有频率非负。

## 1　抛物缩放

[J10](Joint.md) 的各区上端合起来给
\[
                |\widehat\rho(u,t)|
                   \le C(1+|u|+\sqrt{|t|})^{-1}.                \tag{P2}
\]
例如在 \(|t|\gtrsim u^2\) 的高频区，\(|u|/|t|\lesssim |t|^{-1/2}\)，低 \(u\) 的部分用 \(O(1/|t|)\)。取任意固定实 \(\beta\ne0\)，在 \(t=\beta u^2\) 且 \(|u|\to\infty\) 时有
\[
 \widehat\rho(u,\beta u^2)
       =\sum_{p\in P}e^{\tau l_p(u,\beta u^2)}
                  \left(\frac{D_p(\beta)}u+O_\beta(u^{-2})\right).
                                                                  \tag{P3}
\]
没有点时直接读作 \(O_\beta(u^{-2})\)。确实在这一方向，J6、J8 的慢根组扣去相位后为 \(1/u\) 的全纯函数，常数为 \(A_p\)。相应水平线上的慢根振幅也在 \(1/u\) 全纯。非水平线的 J9 只有 \(O_\beta(u^{-2})\)。各快部分为 \(O(e^{-c_\beta u^2})\)。因同一个归一多项式以 \(1/u\) 为变量，\(u\) 的两个符号共享同一个 \(D_p(\beta)\)。在避开零的实 \(\beta\) 紧段，展开局部一致且系数实解析。这里还未假设 \(D_p\) 在 \(\beta=0\) 的连续性。

固定 \(p_0\in P\)，取正测度
\[
   \sigma_L=L\,\big((R,V)\mapsto
         (L(R-\tau v_{p_0}),L^2(V-\tau s_{p_0}))\big)_*\rho ,
                         \qquad L\to+\infty .
\]
其 Fourier 变换模由 P2 一致控制为 \(C/(|\xi|+\sqrt{|\theta|})\)。此函数局部可积，乘任一 Schwartz 函数绝对可积。在不碰两条坐标轴的任一紧频率区，由 P3，
\[
   \widehat{\sigma_L}(\xi,\theta)
       \longrightarrow \frac{D_{p_0}(\theta/\xi^2)}{\xi}
                   \quad\text{在分布意义下}.                       \tag{P4}
\]
因为 \(u=L\xi,\ t=L^2\theta\)，其余项的相位为
\(\tau((v_p-v_{p_0})L\xi+(s_p-s_{p_0})L^2\theta)\)，至少一项频率逃向无穷，故在测试函数上趋零。先在这样的紧区取限，再由上述可积控制去掉截断，得到整个频率平面的温和分布极限。更明确地，P4 的函数在轴外也继承该上端，因局部测试函数积分满足同一支配不等式；坐标轴附近无额外分布质量。

右边关于 \(\xi\) 奇，所以逆变换关于第一坐标奇。但 \(\sigma_L\) 为正，分布极限也在所有非负紧支撑光滑测试函数上非负。将任一这类函数和它的第一坐标反射同时测试，得到值必须为零。因此每个 \(D_p(\beta)=0\)，先几乎处处，再由局部解析性在全部实 \(\beta\ne0\) 成立。

## 2　第一次回到各频率区域

以下沿 J10 的归一振幅约定。消掉 P3 的一次项后，
\[
 \begin{array}{c|c}
   \text{区域}&\text{新振幅上端}\\ \hline
   |t|\lesssim |u|& C/N\\
   |u|\lesssim |t|\lesssim u^2 &C/M\\
   |t|\gtrsim u^2 &C/M .
 \end{array}                                                       \tag{P5}
\]
第一行不变。在 \(|t|\asymp u^2\) 是 \(O(1/N^2)\)，由 P3 的全纯余项。在 \(|t|\gg u^2\)，J12 之后的慢根残差已含 \(z d\)，其中 \(z=1/u,\ d=u^2/t\)。固定小非零 \(d\) 时，P3 的首项正是这个残差的一阶 \(z\) 系数，因为非水平线只贡献二阶以上。由一变量唯一性，在整个小 \(d\) 盘内首项消失。因此这里有 \(O(z^2 d)=O(1/M)\)。J13 的快根差为 \(O(|d|e^{-cN^2})\)，非水平线则为 \(O(1/M)\)。

在 \(|u|\ll |t|\ll u^2\) 令 \(\delta=u/t,\epsilon=t/u^2\)。J4–6 的角点振幅先减点和相应水平线的慢部分。该水平线去点后是 \(1/u=\delta\epsilon\) 的全纯函数且在零为零，因而剩余仍含 \(\delta\epsilon\)。固定实 \(\epsilon\ne0\)，P3 给一次 \(\delta\) 系数为零。于是角点振幅中额外含一份 \(\delta\)，故为 \(O(\delta^2\epsilon)=O(1/M)\)。其余非水平线和快项也满足同界。所有可除因子只用小双盘全纯性，两次缩盘后归一导数仍获同样上端。由 P5 及低频界，
\[
                    |\widehat\rho(u,t)|\le C/(1+|u|+|t|).        \tag{P6}
\]

## 3　普通缩放

取实 \(b\) 避开有限个碰撞方向。在 \(t=b u\)，J5、J8 及各线 J9 给
\[
 \widehat\rho(u,bu)=
       \sum_{p\in P}e^{\tau l_p(u,bu)}
               \left(\frac{E_p(b)}u+O_b(u^{-2})\right).
                                                                  \tag{P7}
\]
这里必须减掉**所有**直线的首项。J9 中每个相位正是某个 \(l_p\)，因此可逐点合并，振幅在 \(1/u\) 全纯。系数在 \(b\) 的任一无碰撞区间实解析。取
\[
           \sigma'_L=L\,\big((R,V)\mapsto
                  L(R-\tau v_{p_0},V-\tau s_{p_0})\big)_*\rho .
\]
由 P6，变换模至多 \(C/(|\xi|+|\theta|)\)，在二维仍局部可积。在 \(\xi\ne0\) 且 \(\theta/\xi\) 非碰撞方向上，分布极限为 \(E_{p_0}(\theta/\xi)/\xi\)。和 P4 一样，支配估计排除有限条例外直线上的附加分布。该极限在 \((\xi,\theta)\mapsto(-\xi,-\theta)\) 下变号，逆变换也变号，正性迫使它为零。因此所有准许方向的 \(E_p(b)\) 都是零。

## 4　第二次回到各区域

J10 的最终振幅上端可取
\[
 \begin{array}{c|c|c}
 \text{区域}&\text{第二宽度}&\text{振幅上端}\\ \hline
 |t|\le C_1 |u|&1\le M\lesssim N & C/(N M)\\
 C_1|u|\le|t|\le C_2u^2&N\lesssim M\lesssim N^2 & C/N^2\\
 |t|\ge C_2u^2&M\gtrsim N^2&C/M .
 \end{array}                                                       \tag{P8}
\]
远离碰撞的普通区直接由 P7 得 \(O(1/N^2)\)。固定碰撞方向 \(b_0\)，有界 \(q=t-b_0u\) 的 \(M=1\) 块不变。若 \(1\ll |q|\ll |u|\)，在 J11 的 \(\sigma=1/q,\delta=q/u\) 双盘内，残差已含 \(\sigma\delta\)。其他方向的非水平线去点后振幅在
\[
                1/(t-bu)=\sigma\delta/(b_0-b+\delta)
\]
处全纯并含同一因子，水平线慢部分的 \(1/u=\sigma\delta\) 也如此。逐点相位合并后，固定任一小实非零 \(\delta\)，P7 使一次 \(\sigma\) 系数为零。故得到 \(O(\sigma^2\delta)=O(1/(NM))\)。

再看 \(|u|\ll|t|\ll u^2\)，沿第 2 节的 \(\delta,\epsilon\)。加入非水平线时
\[
                  1/(t-bu)=\delta^2\epsilon/(1-b\delta)
\]
仍含 \(\delta^2\epsilon\)。固定任一小实非零 \(\delta\)，此时 \(b'=1/\delta\) 不是碰撞方向。P7 给一次 \(\epsilon\) 系数为零。于是整组去相位后的振幅为 \(O(\delta^2\epsilon^2)=O(1/N^2)\)。其余各区在 P5 已达到 P8。以上因子判断都在实参数上先成立再全纯延拓，振幅的归一导数同阶。

## 5　弱端点求和

按 [Joint §6](Joint.md) 作频率分解。取二进 \(K\ge1\)，把 \(N\le K,M\le K^2\) 的逆变换之和记为 \(f_{\rm low}\)，其余为 \(f_{\rm high}\)，固定紧频率块计入低端。低 \(u\) 的单独部分等同 \(N=1\) 和 \(C/M\)。由每块的无穷范和二范分别至多 \(CaNM\)、\(Ca\sqrt{NM}\)，P8 给
\[
             \|f_{\rm low}\|_\infty\le C K,\qquad
             \|f_{\rm high}\|_2\le C K^{-1/2}.                  \tag{P9}
\]
具体地，对每个二进 \(N\le K\)，低端三行按 \(M\) 求和分别为 \(O(1+\log N),O(N),O(N(1+\log(K/N)))\)。再按二进 \(N\) 求和为 \(O(K)\)。对每个 \(N>K\)，三行二范按 \(M\) 直接求和，每一行都至多 \(C/\sqrt N\)。对 \(N\le K\) 而 \(M>K^2\) 的部分，用 \(C\sqrt{N/M}\) 得 \(C\sqrt N/K\)。不同分区的固定倍数边界只改变常数，以上全用三角不等式。

取 \(\lambda\) 足够大，选 \(K\asymp\lambda\) 使低端上界至多 \(\lambda/2\)，Chebyshev 不等式给 P1 第一式。小 \(\lambda\) 用 \(L^1\)。再以分布函数积分即得全部 \(1\le p<3\)。固定实 \(w\) 的热偏置仅乘有界正权，因此保持结论。

## 6　为什么一般不能写强 \(L^3\)

给一个只在 V1 层面的边界例。取
\[
       M(u,w)=\begin{pmatrix}
                    -a+s_1 w & a\\
                      a & -a+s_2 w-Du^2
               \end{pmatrix},\qquad
                 a,D>0,\quad s_2>s_1 .
\]
其 \(u=0\) 截面经一个固定酉变换后具有 V1 的形式。用厄米部得实部上界 \(\ell_1(\Re w)+D|\Im u|^2\)，实 \(u,w\) 上 \(\operatorname{Tr}e^{\tau M}\) 为正。按非对角项的有序切换展开，只有偶数次切换给迹。若在第二状态总停留 \(b\) 单位时间，能量为 \(V=\tau s_1+(s_2-s_1)b\)，动量为方差 \(2Db\) 的中心高斯。没有切换时，第一状态给一个点，第二状态给一条水平线。恰好两次切换的两种初、末状态分别给 \(a^2e^{-a\tau}(\tau-b)\,db\) 和 \(a^2e^{-a\tau}b\,db\)。故扣完点线后，二维密度至少有
\[
     \frac{a^2\tau e^{-a\tau}}{s_2-s_1}
           \frac{\exp(-R^2/(4Db))}{\sqrt{4\pi Db}},
           \qquad 0<b<\tau .
\]
取 \(|R|\le\sqrt b\)，密度三次幂在 \(b=0\) 附近至少有常数倍 \(\int_0^\epsilon db/b\)。这个例子满足全部 V1 时长及正性，并未构造原 Wilson 史。因此从这里列出的极限条件本身不能将 P1 改成强 \(L^3\)。
