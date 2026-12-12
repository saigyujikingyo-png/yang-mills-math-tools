# 长宽同时发散的原矩形

本页给出 [上轮 (57)](../spatial-maxwell66/LOOPS.md) 在周长尺度的首项。沿用 [COST](COST.md) 的原概率、不可约表示和 Casimir，设
\[
       \kappa_\pi=\mathcal C_\pi\mathscr G(0),\qquad
       w_\pi(u,v)=E\,\mathrm{ReTr}\,\pi(W_{u,v})/\dim\pi.
\]
令 \(u\ge v\to\infty,\ \beta\to\infty\)，四个周期都至少 \(4u\)。则
\[
 \boxed{\qquad
       v=O(\beta)\quad\Longrightarrow\quad
       -\log w_\pi(u,v)
         =(\kappa_\pi+o(1))(u+v)/\beta .
            \qquad}                                                \tag{21}
\]
长边 \(u\) 可以任意增长，只需满足周期约束。先取有界的 \(u/\beta\)，其中包含 \(u/\beta\to0\)。下文以 \(a_*=u/\beta\) 和 \(q=\exp(-\kappa_\pi a_*)\) 简写，不以 \(a_*\) 表示格距。

## 1　整条直路与横向平均

令 \(S\) 为长度 \(u\) 的 \(i\) 向直路矩阵，\(F_s\) 如 [FLOW](FLOW.md)。令 \(\langle\cdot,\cdot\rangle_2\) 表示在同一真实原场上的归一实迹内积。固定 \(s\) 后任意两条偏移路的内积，是沿 \(i\) 方向看、短端为同一条固定连接路的 (1)。确实，起、终两端的横向偏移段按相同轴序构造，在迹中一对前缀与另一对后缀分别连成反向的同形折线。适用 [TUBES (20)](TUBES.md)。令 \(r\) 如 (9)，则
\[
         \langle S,F_r\rangle_2= q+o(1),\qquad
         \|F_r\|_2^2=q+o(1).                                      \tag{22}
\]
以下分别说明 \(a_*\) 很小时的误差及两点分离。

由 (52) 和两次矩形换轴，
\(\|S-F_s\|_2\le C\sqrt{a_*}\)，\(s\le u/16\)。令 \(S_\delta\) 表示偏移为 \(\delta\) 的单路。对任意这样的平均 \(F\) 有
\[
  \langle S,F\rangle_2=1-\tfrac12 E_\delta\|S-S_\delta\|_2^2,\qquad
  \|F\|_2^2=1-\tfrac12 E_{\delta,\delta'}\|S_\delta-S_{\delta'}\|_2^2 .
\]
范数比较本身给出的精度在 \(a_*\to0\) 时还不够得出 (21)，为此还会保留对原直路的条件方差。

对每个固定 \(s\)，(20) 给
\(\langle S,F_s\rangle_2\ge q-o_s(a_*)\) 和
\[
  q-o_s(a_*)\le\|F_s\|_2^2\le
  q+C_A a_* E_{\delta,\delta'}\mathscr G(\delta-\delta')+o_s(a_*).
                                                                    \tag{23}
\]
积分中的格林函数在垂直于 \(i\) 的三维空间，另一个横坐标置零。由 Fourier 可积性，均匀偏移差的这个期望随 \(s\to\infty\) 趋零。同样由 (20) 给出的内积上端中，格林函数改为 \(E_\delta\mathscr G(\delta)\)。先以 (8) 在原极限中固定 \(s\)，再送 \(s\to\infty\)，给出 (22)。对 \(F_r\) 不直接用 (20) 的固定横路极限。

## 2　按真实外部条件平均，避开小范数除法

在长段中部用 (16) 的固定半宽 \(H\) 横管。将 \(S\) 在管外的条件均值记为 \(C_H\)，每条管只动长度 \(u\) 的 \(i\) 边，两个横向平面上的偏移路均不动。两条横向坐标至少一条距中心大于 \(H\) 的 \(S_\delta\) 是管外可测。定义
\[
   \eta_H=\mathcal C_\pi(\mathscr G(0)-G_D(0,0))\ \downarrow0,
                     \qquad D=[-H,H]^3 .
\]
对固定 \(s>H+1\)，由 (16)、(23) 以及
\(\|S-C_H\|_2\le C\sqrt{a_*}+O_H(\beta^{-1/2})\) 可得
\[
 \begin{split}
 \|C_H\|_2^2&\le q+C_A\eta_H a_*+o_H(a_*),\\
 \|F_s-C_H\|_2^2&\le a_* C_A
       [\eta_H+E_{\delta,\delta'}\mathscr G(\delta-\delta')
                   +(H+1)^2/s^2]+o_{H,s}(a_*).                    \tag{24}
 \end{split}
\]
这里用到的残量上端可将 \(S\) 与一条在管外、横移 \(H+1\) 的平行路相减，由 (52) 即得，常数可取与固定 \(H\) 无关。对管内占比至多 \((H+1)^2/s^2\) 的少数偏移，用
\[
 \langle S-C_H,S_\delta\rangle_2
     =\|S-C_H\|_2^2+\langle S-C_H,S_\delta-S\rangle_2=O_A(a_*).
\]
这就给出 (24)。它同时说明
\(\|S-C_H\|_2^2\) 的下端为 \(1-q-O_A(\eta_H a_*)-o_H(a_*)\)。

由 (8)、(10) 及 (24)，对每个固定 \(B\)，
\[
 \limsup\frac{\|M_{u,B}-C_H\|_2^2+\|F_r-C_H\|_2^2}{a_*}
                 \le C_A\eta_H.                                   \tag{25}
\]
此处先取原极限，再放开中介尺度 \(s\)。以下直接使用平方距离，另对各个端点方向给出上端。

对 \(M\) 或 \(F_r\)，其路径的中部长度 \(u-O_B(r)\)，均匀偏移 \(r^2\) 种。两独立路径的偏移有至少一坐标相距 \(>2H+1\) 时，在整个中部使用两个不相交的 (16)，前后连接路不触及它们。其余概率 \(O((H+1)^2/r^2)\) 乘以 \(1-q\le C a_*\) 即可支付。因此
\[
    \|M\|_2^2,\ \|F_r\|_2^2\ \le q+o_B(a_*) .
\]
对于 (11) 的任一正权早期边 \(e\)，条件于使用该边后各单个偏移的概率不超过 \(1/(a_e r^2)\)，相同论证给
\[
               E\|\mathcal M_e\|^2\le a_e^2[q+o_B(a_*)].           \tag{26}
\]
两次估计都是先固定 \(H\) 取原极限，再令 \(H\) 增大。取 \(a_e=0\) 时直接去掉该项。

结合 (10) 和 (22)，后面还会用到
\[
                \|M\|_2^2=q+o_B(1) .                              \tag{27}
\]
此处只要求范数的绝对误差趋零。

## 3　两个端点的传播

记 \(g\) 为 \(M\) 的环境延拓。由 (7)、(11) 和 (26)，
\[
 \beta E\operatorname{Var}_\xi g\ \le\
    2\mathcal C_\pi\mathcal E_B(\delta_0-\mu_B)\,q+C_A/(2B+1)+o_B(1).
\]
结合 (2)、(3)、(27)，因 \(q\ge e^{-A\kappa_\pi}\)，存在 \(\epsilon_B\downarrow0\) 使
\[
 \tfrac12 E\|M(X_0)-M(X_v)\|^2
  =\|M\|_2^2-Q_M(v)
    \le q(1-e^{-\kappa_\pi v/\beta})
                   +(\epsilon_B+o_B(1))\,v/\beta .                  \tag{28}
\]
指数化时可用 \(-\log(1-y)\le y+2y^2\) 于 \(0\le y\le1/2\)。传播方向为 \(j\)，两个端点保留真实时间键。将两片分别换为其 \(C_H\)，两片的误差范数就是 (25)，因为每个被比较的矩阵使用同一对时间键。由范数三角不等式，
\[
 \tfrac12 E\|C_H(X_0)-C_H(X_v)\|^2
   \le q(1-e^{-\kappa_\pi v/\beta})
      +C_A(\epsilon_B+\sqrt{\eta_H}+o_{H,B}(1))\,a_* .             \tag{29}
\]
这里 \(C_H(X_t)\) 记围绕该行的原四维外部预测，允许读到相邻 \(j\) 层，绝未当作单片乘法算子用于 (2)。

## 4　原场还需单独支付直路的损失

取 \(v>2H+1\)，两个时刻的横管没有共面。真实连接两端的时间键在两管之外。给定共同外部后，两管内各自独立，条件期望仍为各自的 \(C_H\)。因此
\[
 w_\pi(u,v)=\|C_H\|_2^2-
               \tfrac12 E\|C_H(X_0)-C_H(X_v)\|^2 .                  \tag{30}
\]
对 \(\|C_H\|_2^2\) 需要真正的 \(o(a_*)\) 级下端。利用任意固定 \(s\) 的
\(\|S-F_s\|_2^2=1+\|F_s\|_2^2-2\langle S,F_s\rangle_2\)，由 (23) 得
\[
 \|S-F_s\|_2^2\le 1-q+C_A a_* E_{\delta,\delta'}\mathscr G(\delta-\delta')
                   +o_s(a_*).
\]
把偏移表限制在 \(\max(\delta)>H\)，取归一平均 \(\widehat F_s\)，同一论证仍成立，且最后的格林函数平均仍趋零。该平均完全在管外，故
\(\|S-C_H\|_2^2\le\|S-\widehat F_s\|_2^2\)。先取原极限，再送 \(s\to\infty\)，即得
\[
             \liminf\frac{\|C_H\|_2^2-q}{a_*}\ge0 .                 \tag{31}
\]
由 (29)–(31)，最后令 \(H,B\to\infty\)，
\(w_\pi(u,v)\ge e^{-\kappa_\pi(u+v)/\beta}-o(a_*)\)。

上端用四个方向的管同时切断。各长边在两端各留 \(2H+3\) 根不动，不同管无共同作用面。将 (14) 依次相乘再用 (17)，得到
\[
       w_\pi(u,v)
           \le \exp[-(\kappa_\pi-o(1))(u+v)/\beta].                  \tag{32}
\]
固定 \(H\) 时先留 \(G_D(0,0)\)，再取 \(H\to\infty\)。每条边只舍去固定根数，影响为 \(O_H(1/\beta)\)。这样在 \(u\le A\beta\) 时证明了 (21)，包括 \(a_*\to0\) 时两项相差 \(o(a_*)\)。

## 5　任意长边和适用范围

若 \(u/\beta\to\infty,\ v\le A\beta\)，取任意常数 \(B_0>A+1\)，同一周期上先处理 \(u_0=\lfloor B_0\beta\rfloor\)，再对原直路使用 (2) 的对数凸来源 (1)，有
\[
 \frac{-\beta\log w_\pi(u,v)}{u+v}
 \le\frac{u}{u+v}\frac{-\beta\log w_\pi(u_0,v)}{u_0}
 \le \kappa_\pi(1+A/B_0)+o(1).
\]
令 \(B_0\to\infty\)，(32) 给另一向。用子列原则得到 (21)。

(21) 对短边增长至固定倍数的裸参数给出精确首项。当两条边都远超裸参数时，此处只给出 (32) 和下文所述的面积系数上端。它没有推出面积系数的正下端。
