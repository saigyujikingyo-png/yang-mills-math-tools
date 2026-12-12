# 固定形状的真空首值和归一热迹

沿用 [SHAPE (C7)](SHAPE.md) 的原模型、\(f_\beta^\circ,H_\beta,C_G,d\)。置 \(f_\beta=f_\beta^\circ-d I_\infty\)。三条空间周期 \(L_i\) 为偶整数，\(L_i/m\in[c,C]\)，\(V=L_1L_2L_3\)，\(m\to\infty,\ m=o(\sqrt\beta)\)。记 \(\lambda_0\) 为这一空间环面上未归一正转移的真空首值，\(S(t)=\log\operatorname{Tr}(T_0/\lambda_0)^t\)，取与原配分相同的未归一转移并保留全部 Gauss 态和中心扇区。\(T_0\) 的迹归一见 [PRESSURE](../variance62/PRESSURE.md)。本页需要 [INTERCEPT (B1)](../spatial-pressure68/INTERCEPT.md) 的首值信息，确切使用位置在第 2 节。仅有配分公式本身还不足以识别 \(\lambda_0\)。

设 \(a=(a_1,a_2,a_3)\) 为三个正数，\(K>0\)，定义
\[
 \begin{split}
   \Lambda(a)&=\frac{\prod_i a_i}{\pi^2}
        \sum_{q\in\mathbb Z^3\setminus\{0\}}
                       \Big(\sum_i a_i^2 q_i^2\Big)^{-2},\\
   \mathcal B(K;a)&=-2\sum_{q\in\mathbb Z^3\setminus\{0\}}
              \log\!\left(1-e^{-2\pi K(\sum_i q_i^2/a_i^2)^{1/2}}\right),\\
   \Psi(K;a)&=d\left(\tfrac12\log\frac{\prod_i a_i}{K^3}
                                           +\mathcal B(K;a)\right).
 \end{split}
\]
以下可取 \(a=L/m,\ K=t/m\) 随格变化但留在任意固定正紧区间。若其收敛，也可将 \(\Lambda,\Psi\) 的参数换成极限。结论为
\[
 \boxed{\begin{split}
   \log\lambda_0&=V f_\beta+\frac d m\Lambda(L/m)+o_{c,C}(m^{-1}),\\
   S(t)&=H_\beta+C_G+\Psi(t/m;L/m)+o_{c,C}(1).
 \end{split}}                                                       \tag{C10}
\]
第二行的 \(c,C\) 同时约束 \(t/m\)。该行可用实时间谱幂。第一行以实际 \(V\) 计，第二行不带真空的形状能量。

## 1　标量时间乘积和体积修正

设 \(\mathcal P_L\) 是空间动量网格，\(p_i=2\pi q_i/L_i\) 归到 \([-\pi,\pi)\)，
\[
    \omega(p)=2\operatorname{arsinh}
                       \left(\sqrt{\sum_{i=1}^3\sin^2(p_i/2)}\right).
\]
对正整数 \(t\)，沿时间动量取乘积得到
\[
 \log\det{}'\Delta_{t,L}
  =2\log t+t\sum_{p\in\mathcal P_L}\omega(p)
       +2\sum_{p\in\mathcal P_L\setminus\{0\}}
                                      \log(1-e^{-t\omega(p)}).       \tag{C11}
\]
因为每个时间因子为
\(2\cosh\omega(p)-2\cos(2\pi j/t)
=e^{\omega(p)}|1-e^{-\omega(p)+2\pi\mathrm i j/t}|^2\)。
\(p=0\) 时略去 \(j=0\)，余积为 \(t^2\)，由 \(z^t-1\) 在 1 处的导数即得。末行对数项之和含系数 2 时趋于 \(-\mathcal B(t/m;L/m)\)，误差 \(o_{c,C}(1)\)。事实上 \(t\omega(p)\ge c'|q|\)，在任一固定 \(q\) 处线性近似的误差趋于零，故能求和。

还有
\[
          \sum_{p\in\mathcal P_L}\omega(p)
               =V I_\infty-\Lambda(L/m)/m+O_{c,C}(m^{-3}).         \tag{C12}
\]
取普通三维 Fourier 系数 \(\widehat\omega(k)\) 用积分因子 \((2\pi)^{-3}\)。由与 (C11) 相同的分解，将时间角连续积分，\(\widehat\omega(0)=I_\infty\)。对 \(p\ne0\) 可直接积分 \(\log(1-e^{-\omega+i\theta})\) 的级数，奇点整体仅为局部可积对数。对 \(k\ne0\) 有
\[
            \widehat\omega(k)=-\frac1{\pi^2|k|^4}+O(|k|^{-6}).
\]
为证，取光滑径向截断 \(\chi\)，原点附近等于一且支撑在基本域内部。首项 \(\chi(|p|)|p|\) 的 Fourier 系数为
\[
    \frac1{2\pi^2|k|}
        \int_0^\infty \chi(r) r^2\sin(|k|r)\,dr.
\]
分部积分给首项 \(-1/(\pi^2|k|^4)\)，其余比任意固定负幂更小。余函数在原点附近各固定阶 \(j\) 的微分至多 \(C_j |p|^{3-j}\)。可写 \(p=r e\) 沿单位向量显式展开 \(\omega(re)=r+r^3 b(r,e)\)，其中 \(b\) 在小半径和球面上光滑。用二进壳 \(|p|\asymp s\) 分部积分，余函数系数总计至多
\(C\sum_s s^6(1+s|k|)^{-8}=O(|k|^{-6})\)，原点外为光滑周期函数项。于是 Fourier 级数绝对收敛，网格和仅保留 \(k=(L_i q_i)_i\)。求和即得 (C12)，包括符号。这里的形状修正也可与 [Chinta、Jorgenson、Karlsson 的离散环面定理](https://arxiv.org/abs/0806.2014) 比较，(C11)–(C12) 直接给出了本页需要的时间分解与常数。

## 2　截距下端怎样识别斜率

对同一组空间周期及同一裸参数令
\[
  b_{\beta,L}=V f_\beta^\circ-d\sum_{p\in\mathcal P_L}\omega(p),\qquad
            D_{\beta,L}=\log\lambda_0-b_{\beta,L}.
\]
这里 \(b_{\beta,L}\) 只是一个实数。以下全部固定比极限都保留实际格上的这两个量。对偶时间 \(t\) 和 \(F(t)=\log Z^{\rm raw}_\beta(t,L)\)，由 (C7)、(C11)，
\[
 \begin{split}
 F(t)&=t b_{\beta,L}+H_\beta+C_G+\Psi(t/m;L/m)+o(1),\\
 S(t)&=H_\beta+C_G+\Psi(t/m;L/m)-tD_{\beta,L}+o(1).
 \end{split}                                                       \tag{C13}
\]
在此先取任意固定 \(K\ge 2\)，并令 \(t_K\) 为距 \(K m\) 最近的偶数。由 [INTERCEPT (B1)](../spatial-pressure68/INTERCEPT.md) 的第二式，有
\[
          S(t_K)\ge H_\beta-C_1\log(2K)-o_{K,c,C}(1).
\]
确切地，可把其基准二幂取为不超过 \(\min(1,c)m\) 的最大二幂，长宽比参数取 \(C_2(c,C) K\)。\(C_1\) 可依 \(c,C\)，与 \(K\) 无关。这里使用该文对小于 \(\beta^{1/4}\) 的基准尺度的延伸，见 [AUDIT §3](AUDIT.md)。本段只需这份 \(O(\log K)\) 下端，或任一 \(o(K)\) 代价的同类下端。

正谱给 \(S(t_K)\le 2F(t_K)-F(2t_K)\)。结合 (C13) 夹住未知斜率，得
\[
 \begin{split}
  \Psi(2t_K/m;L/m)-\Psi(t_K/m;L/m)+o_{K,c,C}(1)
      &\le t_K D_{\beta,L}\\
      &\le C_G+\Psi(t_K/m;L/m)+C_1\log(2K)+o_{K,c,C}(1).
 \end{split}
\]
所有 \(\Psi\) 在该范围内绝对值至多 \(C_3\log(2K)\)，因指数和按 \(K\) 衰减。故每一固定 \(K\) 都有
\[
          \limsup_{\beta\to\infty}m|D_{\beta,L}|
                       \le C_4\frac{\log(2K)}K .
\]
此处 \(\beta\to\infty\) 沿所给 \(m\to\infty,\ m=o(\sqrt\beta)\) 的格族。再送 \(K\to\infty\) 得 \(D_{\beta,L}=o(m^{-1})\)。(C12) 和 (C13) 现在给 (C10)。对任意 \(t/m\) 留在正紧区间的实时间，以两侧相邻偶整数及 \(S\) 的单调性夹住，\(\Psi\) 在该范围上一致连续，故同式成立。整个论证只在相同空间、相同原转移上选不同时长，没有以两个不同格子的首值作相消。

## 3　一短三长时的对数项

固定 \(A\ge2\)，先取 (C10) 的格极限，再令 \(A\to\infty\)。记
\[
 \Lambda_0=\Lambda(1,1,1),\quad
 B_2=-2\sum_{q\in\mathbb Z^2\setminus\{0\}}
                         \log(1-e^{-2\pi|q|}),\qquad
 c_*=\frac1{2\pi}\sum_{q\in\mathbb Z^2\setminus\{0\}}|q|^{-3}+B_2 .
\]
用 \(Am,m\) 表示周期比趋于 \(A,1\) 的偶整数，取 \(S_2(t)=2S(t)-S(2t)\)。存在衰减率 \(\eta>0\)，使
\[
 \boxed{\begin{split}
 S(m;Am,Am,Am)
 &= H_\beta+C_G+d\left(\frac{\pi^2}{45}A^3
          -\tfrac12\log A+c_*-\frac{\Lambda_0}{A}\right)
                      +O(e^{-\eta A})+o_A(1),\\
 S_2(m;Am,Am,Am)
 &= H_\beta+C_G+d\left(\frac{\pi^2}{24}A^3
          -\tfrac12\log(2A)+c_*\right)
                      +O(e^{-\eta A})+o_A(1),\\
 S(Am;m,Am,Am)
 &= H_\beta+C_G+d\left(-\tfrac12\log A+B_2\right)
                      +O(e^{-\eta A})+o_A(1).
 \end{split}}                                                       \tag{C14}
\]
在原 \(\log Z^{\rm raw}-N f_\beta\) 中，取第一行删去 \(-d\Lambda_0/A\) 即可。

为证，(C11)–(C12) 给同一个标量行列式扣去 \(N I_\infty+2\log m\) 的极限为
\(2\log K-K\Lambda(a)-\mathcal B(K;a)\)。
只对这一确定的无扭转算式交换两个轴，取 \((K;a)=(1;A,A,A)\) 和 \((A;1,A,A)\)，得
\[
 \mathcal B(1;A,A,A)=A\Lambda(1,A,A)-\Lambda_0/A
                              +\mathcal B(A;1,A,A)-2\log A .
\]
\(\mathcal B(A;1,A,A)=B_2+O(e^{-\eta A})\)，因为第一整数非零时指数有 \(\sqrt{A^2 q_1^2+q_2^2+q_3^2}\ge (A|q_1|+|(q_2,q_3)|)/\sqrt2\)。另有
\[
     A\Lambda(1,A,A)=\frac{\pi^2}{45}A^3
           +\frac1{2\pi}\sum_{q\in\mathbb Z^2\setminus\{0\}}|q|^{-3}
                          +O(e^{-\eta A}) .
\]
确实，后两整数同时为零给
\(\pi^{-2}A^3\cdot2\zeta(4)=\pi^2 A^3/45\)，其中 \(\zeta(4)=\pi^4/90\) 亦由 \(x^2\) 在 \([-\pi,\pi]\) 上的 Fourier 级数和 Parseval 得出。其余固定 \(q\ne0\)，对第一整数求和用
\[
 \sum_{j\in\mathbb Z}(j^2+s^2)^{-2}
 =\frac{\pi}{2s^3}\coth(\pi s)+\frac{\pi^2}{2s^2}\operatorname{csch}^2(\pi s),
                      \qquad s=A|q|.
\]
将 \(e^{-s|x|}\) 以 \(2\pi\) 周期求和，在零点比较 Fourier 系数和直接几何级数得到
\(\sum_j(j^2+s^2)^{-1}=\pi\coth(\pi s)/s\)，再对 \(s\) 求导即证。余项求和指数小。合并得到第一、三行。第二行对第一行取 \(2S(m)-S(2m)\)，后者用 \(A/2\)，所以 \(1/A\) 项精确消去。

(C14) 的首行三次项与两种横向极化的自由热迹一致。这里的先后极限要求先固定 \(A\)，且需先扣 \(H_\beta\)。沿给定细格轨迹，周期 \(O(\sqrt\beta)\) 的物理长度趋于零，未得固定物理时间的统一热迹上端。
