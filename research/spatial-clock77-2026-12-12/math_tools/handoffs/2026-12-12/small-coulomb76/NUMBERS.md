# 立方的角积分及有理包围

以下 \(F,G\) 取 [SHAPE](SHAPE.md) 的 \(d=(1,1)\)。\(S\) 是基本表示 \(SU(2)\) 在 \(h=\beta^{-1/2}\) 约定下指数中 \(1/h\) 前的形状系数。定义
\[
 \begin{split}
 I&=\int_0^1\sqrt{2F(2\pi x)}\,dx,\qquad S=\pi\sqrt2\,I,\\
 S_2&=\pi\sqrt2\int_0^1\frac{G(2\pi x)}{\sqrt{2F(2\pi x)}}\,dx,\\
 T&=\int_0^{2\pi}\frac{d\theta}{\sqrt{4F(\theta)}} .
 \end{split}                                                       \tag{N1}
\]
故 [AXIS (6)](../spatial-flux76/AXIS.md) 中立方中心步的格值为
\(S(L)=S+S_2/L^2+O(L^{-4})\)。\(T\) 是独立核对的另一角积分。它没有作为格谱指数证明的输入。

[check.py](check.py) 检验的闭区间如下。只用整数与有理数运算。

| 量 | 下端 | 上端 |
|---|---:|---:|
| \(I\) | 1.402661822100239988144712031 | 1.402661822100239988144712032 |
| \(S\) | 6.231862277415281857631935684 | 6.231862277415281857631935685 |
| \(2S\) | 12.463724554830563715263871368 | 12.463724554830563715263871369 |
| \(T\) | 3.918312863094109891057960123 | 3.918312863094109891057960124 |
| \(2F(\pi)\) | 3.210481948723953936655099270 | 3.210481948723953936655099271 |
| \(S_2\) | 2.215056998027966824195824712 | 2.215056998027966824195824714 |

## 1　连续主项和格修正的指数收敛级数

把 [SHAPE (P3),(P5)](SHAPE.md) 的零横向动量单列。对 \(z=(u,v)\in\mathbb Z^2\setminus\{0\}\)，令
\(r=|z|,\ \rho=2\pi r,\ \zeta=(u^4+v^4)/r^4\)，并用积分
\(K_\nu(X)=\int_0^\infty e^{-X\cosh t}\cosh(\nu t)\,dt\)。在 \(0\le\theta\le2\pi\) 上有
\[
 \begin{split}
 F(\theta)&=\frac{\theta(2\pi-\theta)}{2\pi}
          +\sum_{n\ge1} f_n(1-\cos(n\theta)),\\
 G(\theta)&=\frac{\theta^2(2\pi-\theta)^2}{48\pi}
          +\sum_{n\ge1} g_n(1-\cos(n\theta)),\\
 f_n&=\frac4n\sum_{z\ne0} r K_1(n\rho),\\
 g_n&=\sum_{z\ne0}\frac{\rho^4}{48\pi}
        \{K_4(n\rho)+(3+4\zeta)K_0(n\rho)\}.
 \end{split}                                                       \tag{N2}
\]
零横向项分别来自 \((2/\pi)\sum(1-\cos(n\theta))/n^2\) 和
\((1/\pi)\sum(1-\cos(n\theta))/n^4\)。其余项把 (P3),(P5) 中连续变量换成 \(\rho\sinh t\)，此时三维频率的模为 \(\rho\cosh t\)，并用
\(\cosh^4 t+\sinh^4 t=(3+\cosh4t)/4\)。在此仅沿一轴扭转，横向整数 \(z\) 已遍历正负频率。

为同时去掉两个端点的平方根，取
\[
 \theta=\pi(1-\cos w),\qquad
 2F(\theta)=\pi\sin^2 w(1+\eta(w)),\qquad
 \eta(w)=\frac2\pi\sum_{n\ge1} f_n
                  \frac{1-\cos(n\theta)}{\sin^2 w}.
\]
\(\sin w=0\) 处商为可去奇点，值零。三个函数
\[
 A=\sin^2 w\sqrt{1+\eta},\qquad B=(1+\eta)^{-1/2},\qquad
 C=G(\theta) B
\]
均偶且以 \(\pi\) 为周期。记 \(\langle\cdot\rangle\) 为 \(0\le w\le 2\pi\) 上的归一积分。则
\[
      I=\tfrac12\pi^{3/2}\langle A\rangle,\quad
      T=\tfrac12\pi\sqrt{2\pi}\langle B\rangle,\quad
      S_2=\tfrac12\pi\sqrt{2\pi}\langle C\rangle.                    \tag{N3}
\]
尤其原有 \(1/\sqrt F\) 的两端均未截去。

## 2　求和截断与外层积分

\(\cosh t\ge1+t^2/2\) 给
\[
 K_\nu(X)\le \sqrt{\frac{\pi}{2X}}\exp(-X+\nu^2/(2X)).
\]
对 \(X=n\rho\)，当 \(\nu=0,1,4\) 时分别可用 \(1/2,0.55,2\) 乘
\(e^{-2\pi nr}/\sqrt{nr}\) 作上端。取 \(q=\|z\|_\infty\)，每壳 \(8q\) 点，\(q\le r\le\sqrt2 q\)。在 \(|\operatorname{Im}w|\le1/4\) 上，\(|\operatorname{Im}\theta|\le\pi\sinh(1/4)<1\)，且
\[
 \left|\frac{1-\cos(n\theta)}{\sin^2 w}\right|
       \le \frac{(\pi n)^2}{2}e^n.
\]
这里用 \(|1-\cos z|\le |z|^2 e^{|\operatorname{Im}z|}/2\)，再对 \(\theta,2\pi-\theta\) 取较小模，因为
\(\min(|1+\cos w|^2,|1-\cos w|^2)\le|\sin^2w|\)。

令 \(k=nq\)，给定 \(k\) 至多有 \(k\) 种分解。于是
\[
  |\eta|\le71\sum_{k\ge1} k^3/148^k<3/5,\qquad
  |G|\le3+4096\sum_{k\ge1} k^6/148^k<100.                         \tag{N4}
\]
具体地，\(\eta\) 的一壳贡献至多
\(4\pi\cdot0.55\cdot2^{1/4}\cdot8 q\sqrt{nq}\,e^{-5nq}\)，
\(g_n\) 的每一横向频率至多
\(256 q^4 e^{-6nq}\)。另用 \(|1-\cos(n\theta)|\le2e^n\)。\(G\) 的首项是 \(\pi^3\sin^4w/48\)。在实 \(w\) 上 (N4) 中的分母 \(148^k\) 都可改成 \(400^k\)。这些界也证明复条带上级数的正规收敛与解析根的选取。

程序只留 \(nq\le14\)。在实轴上 \(\eta\) 余项小于 \(10^{-33}\)，\(G\) 余项小于 \(10^{-28}\)。在 (N1) 的峰值 \(2F(\pi)=\pi+4\sum_{n\ {\rm odd}} f_n\) 以及 [文献核对](LITERATURE.md) 中的 \(a_n=\pi f_n/2\) 也用 \(10^{-33}\) 上端。对峰值，逐壳的目标绝对值至多是 \(\eta\) 逐壳上端的 \(4/(\pi n^2)\) 倍，且
\((4/\pi)71\sum_{k>14}k^3/400^k<10^{-33}\)。
正项数值判定由前二十项和首个尾项的几何上端给出。

在整个条带上 \(A,B,C\) 的模都小于 200。平移 Fourier 系数积分到边界，第 \(h\) 个系数的模不超过 \(200 e^{-|h|/4}\)。\(N=320\) 个均布节点的平均只保留 \(N\) 的整数倍频率，故每个平均的误差不超过 \(400/(e^{80}-1)<10^{-31}\)。脚本以偶性和 \(\pi\) 周期性合并成 81 个节点。两个端点的重数各二，其余各四。

## 3　内层 \(K_\nu\) 和整数实现

对 \(X\ge2\pi\)，在整条实轴用偶函数 \(f(t)=e^{-X\cosh t}\cosh(\nu t)\)。
两条 \(\operatorname{Im}t=\pm1\) 上的绝对积分均不超过
\(2 K_\nu(X\cos 1)\le 2K_4(3)<2\)，最后用上节 Gaussian 界。
以步距 \(1/16\) 周期化，求和乘步距再除二，得到
\[
 \left|K_\nu(X)-
    \frac1{32}\sum_{j\in\mathbb Z}
              e^{-X\cosh(j/16)}\cosh(\nu j/16)\right|
            \le \frac{2}{e^{32\pi}-1}.
\]
确实周期化在闭条带绝对收敛，移线得非零 Fourier 频率 \(k\) 的衰减
\(e^{-32\pi |k|}\)。只取 \(|j|\le64\)，余项由单调性用 \([4,\infty)\) 的积分控制。在该段
\(\cosh(\nu t)\le16\cosh^4t\) 且 \(\cosh^3 t\le e^{\cosh t}\)，故积分至多 \((16/5)e^{-5\sinh4}\)。两种误差之和小于 \(10^{-42}\)。

区间端点以 \(10^{64}\) 为单位分母，各次运算向外取整。平方根用整数平方根。用
\(\pi=16\arctan(1/5)-4\arctan(1/239)\)，等式可由正切倍角和所在象限核对，两项各用六十项交错和及首个舍项。余弦只在 \([-4,4]\) 内求到九十六次，余项上端 \(4^{97}/97!\)，高倍角用 Chebyshev 递推。指数先除自变量以 128，在 \([-1,1]\) 用五十六次式加减 \(3/57!\)，再取一百二十八次幂。若自变量上端不超过 \(-126\)，直接包入 \([0,10^{-54}]\)。脚本对每个区间的正分母、各求值范围与最终区间宽度均显式判定。
