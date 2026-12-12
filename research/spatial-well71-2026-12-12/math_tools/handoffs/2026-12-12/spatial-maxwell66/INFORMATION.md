# 原 Wilson 圆的对径互信息和热碰撞熵

沿用[整圆与空间盒](CYLINDER.md)的模型。\(N=2n\) 为偶数，\(4\le N\le r\)，\(L\ge r\)。\(X_t\) 是时刻 \(t\) 的整张真实空间片。记
\[
 I_N=I_P(X_0;X_n),\quad
 S_2(N)=2F_N-F_{2N},\quad
 J(N)=2d\int_{[-\pi,\pi]^3}
       \log\coth\frac{N\omega(p)}{2}\,\frac{d^3p}{(2\pi)^3},
\]
\(\omega(p)=2\operatorname{arsinh}\sqrt{\sum_{i=1}^3\sin^2(p_i/2)}\)。
两端分别作任意独立顶点规范变换均不改变联合律，所以全片互信息也等于两套完整树外弦的互信息。这里要求把两端间的时间链接积分掉，不能把它们同时发给两端。所得结论是
\[
 \begin{split}
     |S_2(N)/V-J(N)| &\le C N\epsilon_\beta,\\
     |I_N/V-J(N)| &\le C\left(N\epsilon_\beta+
                       \sqrt{N\epsilon_\beta\,J(N)}\right),
       \qquad\epsilon_\beta=\beta^{-1/4}\log(2+\beta)^{5/4}.           \tag{22}
 \end{split}
\]
第一行已由[第 56 轮](../charge-pressure56/README.md)得到。下面用同一个有扭转的比较场同时推出两行。

## 1　两端的规范信息

记 \(D_*=D(P\Vert Q)\)，由 (20) 受控。把两片的跨盒边都暂时略去，得到 \(I_{\rm int}\)。在 \(Q\) 下把所有跨盒边换回未定规坐标后，它们仍是独立 Haar 且独立于其余变量。相对熵链式法则给
\[
                0\le I_N-I_{\rm int}\le D_* .                         \tag{23}
\]
具体地，若两端变量为 \(A,C\) 与 \(B,D\)，\(C,D\) 是被略去的边，则
\(E D(P_{C,D|A,B}\Vert{\rm Haar}^{\otimes})\) 扣去
\(E D(P_{C|A}\Vert{\rm Haar}^{\otimes})\) 和
\(E D(P_{D|B}\Vert{\rm Haar}^{\otimes})\) 恰为左侧差。第一项由数据处理上界为 \(D_*\)，另外两项非负。即使 \(Q\) 的李变量不在单值区，也可定义指数推送。

给两张片各自的每个盒作空间树定规，保留各盒根表架。树上 Haar 增量独立，无需报告。在统一的四维盒树坐标中，这时的观测可逆地写为
\[
         Z_0=(A_{0,e})_{e},\qquad
         Z_n=(\operatorname{Ad}_{R_B} A_{n,e})_{B,e}.
\]
指标只取盒内非树边。\(R_B\) 为时刻 \(n\) 处的空间根框架，按取向可用其逆。时刻 0 的空间根就是固定的四维盒根。每片从顶点框架变到空间树增量和空间根框架的变换保持乘积 Haar，故 \(R_B\) 各自独立于全体定规变量及空间树增量。最短对数在单值处共轭等变。这给出 \(I_{\rm int}=I_P(Z_0;Z_n)\)。在 \(Q\) 下 \(Z\) 直接作为线性变量使用，无需对它的指数再取一次对数。

设 \(\mathscr C=(H_B,R_B)_B\)。在 \(P\) 下
\[
 \left|I_{\rm int}- I_P(Z_0;Z_n\mid\mathscr C)\right|
       \le I_P((Z_0,Z_n);\mathscr C)\le C Vh/r^3.                    \tag{24}
\]
第一步是互信息链式法则。第二步不能只凭连续变量维数作出。回到群元坐标，保持 \(Z_0,Z_n\) 的群值固定。对每个盒把 \(R_B\) 吸到该片非树边的共轭中，Haar Jacobian 为 1。跨盒边沿用已经换元的坐标。改变同一盒的 \(H_B,R_B\) 时，完整真实作用的变化至多为 \(C\beta N r^3\) 乘二者变化距离之和，这是逐面估计，含所有跨缝面。其余未读变量在同一 Haar 空间正积分后，关于这两个参数的对数 Lipschitz 上界保留。因而对任意观测，后验密度相对于 \(\mathscr C\) 各坐标概率 Haar 的乘积至多
\((C\beta N r^3)^{2d\,\#\text{盒}}\)。
只需在密度最大点的每个群坐标周围积分半径 \(1/(C\beta N r^3)\) 的球，将各坐标的对数变化相加。对固定乘积 Haar 的平均相对熵支配互信息，这证明 (24)。

## 2　每个扭转的损失恰是同一个行列式差

令 \(Q_c\) 表示 \(Q\) 给定 \(\mathscr C=c\) 后上述两份李观测的联合律，\(P_c\) 同理。每个扭转下，对树外变量的可逆线性变换和根框架旋转不改变条件互信息。对盒内任一横向模，记 \(\omega=\omega(k)\)。从一端到另一端的两条臂各长 \(n\)。消去内部变量后，联合精度的两个对角块是 \(2\sinh\omega\coth(n\omega)I\)，交叉块是
\(-\sinh\omega(I+\operatorname{Ad}_{H_B})/\sinh(n\omega)\)
或其转置。这由内点二阶差分的两个边界解相加，磁权在两个端各算一次。故两张片白化后每个角的典型相关系数为
\[
     s=\frac{|\cos(\phi/2)|}{\cosh(n\omega)} .
\]
由 (18)，
\[
 \begin{split}
       I(Q_c)&=-\tfrac12\sum \log(1-s^2)
              =I_0-\sum_B\Delta_B(H_B),\\
       I_0&=d\sum_{B,k}m_k\log\coth(n\omega(k))
                      =2F_N^0-F_{2N}^0.                              \tag{25}
 \end{split}
\]
第一式直接用
\(1-s^2=(\cosh(N\omega)-\cos\phi)/(\cosh(N\omega)+1)\)。
第二式的配分取同一空间分割，(17) 中与 \(N\) 成正比的所有常数抵消。高频和低频在同一行内，没有另作能量截断。

## 3　用相对熵传递信息密度

对任意非退化 Gaussian 对 \(Q_c\) 写
\(\imath=\log(dQ_c/d(Q_{c,0}\otimes Q_{c,n}))\)。典型相关分解后，在 \(Q_c\) 下
\[
     \imath-I(Q_c)\ \overset{\rm law}{=}\
       \tfrac12\sum_i s_i(\xi_i^2-\eta_i^2)
\]
其中各变量独立标准正态。于是 \(|t|\le1\) 时
\[
    \log E_{Q_c}e^{t(\imath-I(Q_c))}
       =-\tfrac12\sum_i\log(1-t^2s_i^2)\le t^2 I(Q_c).
\]
取 \(D_c=D(P_c\Vert Q_c)\)。由相对熵变分两号及
\(I(P_c)=E_{P_c}\imath+D_c-D_{c,0}-D_{c,n}\)，得
\[
          |I(P_c)-I(Q_c)|
            \le 2D_c+2\sqrt{D_c I(Q_c)}.                             \tag{26}
\]
这里 \(0\le D_{c,j}\le D_c\)，对数矩母函数先取 \(t=\min(1,\sqrt{D_c/I(Q_c)})\)，零分母按极限。相对熵链式法则和数据处理给 \(E_{P_{\mathscr C}}D_c\le D_*\)。故 (20)、(23)–(26) 给
\[
        |I_N-I_0|\le C\big(NV\epsilon_\beta+
                                \sqrt{NV\epsilon_\beta I_0}\big).
\]
这一估计在互信息比坐标维数小很多时仍有用，开根的第二因子只用同一对径表的 Gaussian 互信息。

## 4　频率积分和可检验的尺度

因 \(\omega\asymp |p|\)，
\(0\le\log\coth(N\omega/2)\le C+|\log|p||\)
在原点附近成立，其他位置一致有界。关于 \(p\) 的梯度由 \(C/|p|\) 控制。把开盒网格写为第一卦限中的 Riemann 和，先去掉距原点 \(O(1/r)\) 的小盒，再按壳求和。距原点最近的几个非零项各为 \(O(\log r)\)，在坐标平面上改变重数的总点数为 \(O(r^2)\)。由此
\[
           |I_0/V-J(N)|\le C\log(2r)/r .
\]
用 (19)–(20) 的两配分界及 (25) 得 (22)。若 \(N\to\infty\) 且 \(N^4\epsilon_\beta\to0\)，则
\[
          \frac{N^3 I_N}{V},\quad
          \frac{N^3 S_2(N)}{V}
                         \ \longrightarrow\ \frac{d\pi^2}{24}.        \tag{27}
\]
将 \(p=k/N\) 代入，用原点的可积对数和大 \(k\) 指数包络作支配，剩下的径向积分由
\(\log\coth(x/2)=2\sum_{j\ {\rm 奇},j>0}e^{-jx}/j\)
逐项积分即得。固定偶数 \(N\ge4\) 时两个密度的极限均为严格正的 \(J(N)\)。

此结论适用于全部紧连通矩阵群的上述真实弱耦合格族。保留完整空间信息时，对径两片可以读到热碰撞熵的首项。它也量化了短圈上的困难。在 \(\beta\asymp\log(1/a)\) 的序列上，(27) 只到 \(aN\to0\) 的尺度。无法用该区间内的对径信息量作固定物理时间的统一小上端。
