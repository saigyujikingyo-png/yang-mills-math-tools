# 用次短横周衔接两种角估计

2026-12-30。沿用 Strip、Wide、Magnetic 的假设与记号，含 Rect 的 R10、R12 和 #306 的 Second、Support。四维纯基本表示 \(SU(2)\) 各向同性 Wilson 原律，预定两表与固定横距。记横周从短到长为 \(n_0,n_1,n_2\)，纵长为 \(N\)。取常数 \(c>0\)，固定 \(\lambda\in[1/18,9/34]\)。对于 SP1 及其预定表密度和容量推论，一组充分条件为
\[
 \boxed{\begin{gathered}
   N\to\infty,\qquad n_1\ge c\beta^\lambda,\qquad
   \liminf_{\beta\to\infty}\frac{\log n_0}{\log\beta}>\theta(\lambda),\\
   \theta(\lambda)=
   \begin{cases}
      (1-\lambda)/17,& 1/18\le\lambda\le 11/62,\\
      (2-5\lambda)/23,&11/62\le\lambda\le9/34.
   \end{cases}
 \end{gathered}}                                                   \tag{U1}
\]
端点和交点依次给 \(1/18,\ 3/62,\ 1/34\)。例如 \(\lambda=5/22\) 时最短指数只需大于 \(19/506\)。本页允许第三条横周与次短同阶。在更长的几何上也可直接取 \(\lambda=9/34\)。下文只处理 \(N\ge\beta\)，有界 \(N/\beta\) 子列照旧用固定段三角。

## 1　共同预算

记 \(\nu=\log n_0/\log\beta\)，\(n=n_0,\ p=c\beta^\lambda\)，故增长过程中不把任意保底下界当成 \(n_0\) 的上界。令
\[
 \delta=\nu-\theta,\qquad w=\delta/8,\qquad \zeta=w/20,\qquad
 [s]=z=1/2-4\nu+3w,\quad [e]=-1/2+\zeta .
\]
\(s\) 是 E2 的有效角尺度，在平方源情形即 Magnetic 的 \(S\)。\(R,r,D\) 分别为投影半径、高频截断长度、闭带长度，取 \([R]=a,\ [r]=[D]=h\)。\(\varepsilon=\beta^{-1/2}\)。以下各段都只处理 \(\nu\) 上界小于 \(\lambda\) 的情形，分支外有 W1。忽略整数取整和常数，\(n\ll R\ll r\)，\(R\ll s\)。设 \(p_r=\min(r,p)\)，则
\[
 n p_r^2 r\le v(r)\le nr^3,\qquad
 k=C e\left(\log(2+r)+\frac r{\sqrt{n p_r}}\right),\qquad
 [d]=-1/2+h-(\nu+\min(h,\lambda))/2+6\zeta .                    \tag{U2}
\]
低秩费和高斯分母使用实际 \(v(r)\)。R12 的中心规和好盒覆盖直接给 \(d_0=Ck\)，目标方向放在最后，即使它的周期不是 \(n\)。S4、S11 的其他输入与 Strip 相同。

所有重边估计仍在原格作微分，噪声按原边一次。置
\[
 Q=1+R/n,\quad Q'=1+R/p,\qquad
 T=R^{-2} Q^{1/2}Q',\qquad \mu=n^{-2}+\varepsilon(R^2+n^{3/2}+Qn).
\]
因为两条较长横周都至少为 \(p\)，原边重数上端为 \(C Q(Q')^2\)。E7 的单片平方系数和至多 \(C Q(Q')^2 R^{-5}\)，E24 的矩阵余项至多 \(C Q(Q')^2/(sR^4)\)。令 \(b=(a-\lambda)_+\)，\(t=[T]=-3a/2-\nu/2+b\)。于是
\[
 \begin{array}{c|c}
 T^2/(R\varepsilon)&1/2-4a-\nu+2b\\
 \varepsilon R^2/T&-1/2+7a/2+\nu/2-b\\
 1/(s n^4\varepsilon)&-3w\\
 QR/s&2a-\nu-z .
 \end{array}                                                   \tag{U3}
\]
各行右侧为上端指数。第一行再乘 \(R/s\) 即控制 E24 除以 \(\varepsilon\) 的对应项。E22 一律按 T14 处理。E19、E25 仍只在半径 \(\lfloor n/128\rfloor\) 内调用无重复证明。

## 2　多绕数段

当 \(\lambda=1/18\) 时 W1 已足。设 \(1/18<\lambda\le11/62\)，在
\[
 \theta<\nu\le1/18+(\lambda-1/18)/48
\]
内取
\[
              h=z+w,\qquad
 a=3\theta-(\lambda-1/18)/4-\delta/4 .                          \tag{U4}
\]
更大的 \(\nu\) 子列用 W1，因为右端比 \(1/18\) 大固定常数。此处 \(h>\lambda\) 且 \(\nu<\lambda\)。对所有 \(M\le10R+10\) 的横周期应用 S12、HT9–11 的多绕数估计。由 U2，
\[
 [rd]=-60w+6\zeta,\qquad [Dse/\sqrt{np}]=-61w+\zeta .
\]
HT11 的每次列平移沿非目标轴 \(j\) 最多 \(4D\) 步，按 R10、R13 的矩形界，其误差至多 \(Ce\sqrt M(\sqrt D+D/\sqrt{N_j})\)。因 \(M\min(N_j,D)\ge c'np\)，足够满足 \(Dse/\sqrt{np}=o(1)\)。保留原周期的复制数使 \(v(D)/v(s)\ge D/s=\beta^w\)，带源压强同时有 \(v(r)/v(s)\ge r/s\)。故 W8 对所有这些目标成立。

核对高频正费用，\(B\le CH r,\ J\le CHr^3,\ H=1+\log\beta\)。由 T2 和 \(n p_r^2r\le v\le nr^3\)，
\(v B^2\le CH^2(v+r^4/v)\le C'H^2 n r^3\)，且 \(vJ=H r^4\)。于是
\[
 [v B^2/\beta]\le \nu+3h-1,\qquad
 [v d^2 BJ/\beta]\le -2+7h-\nu-\lambda+12\zeta .
\]
这两指数和 \(3h-1,\ 4h-z-1,\ 4h-2z-2\) 均严格为负，覆盖 S4、S8–12、跨盒和分母的余项。U3 的四项以及 \(a-3\nu,\ 3a-1/2,\ a+t,\ 2a+(a-\nu)-1/2\) 均至多 \(-w\)。E9、E14 仍可用原三重轴计数，E21 用 \(Q\mu\log(2R)\)。故 E3 的上端为 \(C_j\varepsilon\beta^{-w}\log(2\beta)\)，\(j\) 为任一固定矩阶。

## 3　平方磁源段

当 \(11/62\le\lambda\le9/34\) 时，只需处理 \(\theta<\nu\le1/17\)，其余用 W1。取
\[
 a=3/25,\qquad
 h=\max\{(\nu+2z)/3,\ \nu+2z-2\lambda\}+w .                  \tag{U5}
\]
于是 \(a<\lambda,\ a<h\le z\)，\(n\) 是 E12 唯一需要的短轴 \(M\)。若 \(p<r\)，盒内还可有更长的完整横轴。C3 只取 \(+M\) 位移，别的绕数贡献非负，不妨碍此下端。C4 改用 U2 和实际 \(v(r)\)。把 C5 换成
\[
 n^2s^2H/v(r)=o(1),\qquad sd=o(1),\qquad
                   s e r/\sqrt{n p_r}=o(1).                  \tag{U6}
\]
HT11 的 \(D=r\) 带中，长度小于 \(4D\) 的非目标轴取整轴，其他轴取长 \(D\)。任意列平移只需沿各轴一段，长至多 \(4D\) 且至多该轴周期，R10 直接给振幅 \(Ce\sqrt{DM}=o(M/s)\)。整轴不用反射复制，DA53 仍有 \(V/K\ge c'v(r)\)。故 C6 第二个尾换为 \(\exp[-c' v(r)/(n^2s^2)]\)，给 E2。

由 U5，\([n^2s^2/v(r)]\le\max(\nu+2z-3h,\nu+2z-2\lambda-h)\le-w\)。若最大者取 U5 的第二支，\(h>\lambda\)，则 \([sd]=-82w+6\zeta\)。若取第一支，则 \(h\le\lambda+w\)，于是
\[
 [sd]\le 1/6-17\nu/3+5w+6\zeta<0.
\]
最后用 \(\theta\ge1/34\)。同时 \(h\le z\)，所以 \(rd\) 和 \(rkH\) 也有余量。\(h<\nu+2\lambda\) 保证 \(B\le CH\)，\(vB^2/\beta\) 和 \(v d^2 BJ/\beta\) 的上端指数分别为 \(\nu+3h-1,\ 2[d]+4h-1\)，均严格为负。C3 的 \(n^4/\beta\)、S11 的 \(JH/\beta\)、分母与跨盒条件均成立。投影时只一重轴，C7–9 全部照用。U3 和 E19–25 均有至少 \(w\) 的余量，所得 E3 同上。最后两段都按 Support §3–4 的实际前缀长度和二阶矩拼合，即得 U1。

## 4　有限复算

在本目录运行 `python3 -IB curve.py`。每段各核对 56 项预算。第一段在 \((\lambda,\nu)\) 的闭三角形内沿 \(a=\lambda\) 细分，合计五个不同顶点。第二段四顶点足够，因为 \(h\)、\([k]\)、\([d]\) 是凸分段仿射函数，所有含负号的截断长度下界分别按 U5 的两支给出。脚本用有理数验算，端点上允许 \(w=0\) 仅用于凸性推断。U1 的最短指数须严格大于折线值。没有把该折线当成必要条件或连续极限结论。
