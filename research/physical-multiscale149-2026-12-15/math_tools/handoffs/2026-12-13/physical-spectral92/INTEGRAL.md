# 用同一个实参数读缝差的积分

以下引用 [README (2)–(5)](README.md)。为减少下标，本页写 \(s=s_*=0.8001\)，
只在本页与后两页作无量纲积分参数，不是原物理时长。仍用 \(\ell=b\log m\)。
定义
\[
 I_U(z)=\ell\int_a^\infty e^{-\ell z x}D_U(x)\,dx,\qquad \Re z>p/b .
\]
由 (5) 在 \(x=1\) 的上端和两列首指数上端，该积分绝对收敛。
对实的 \(z>p/b\) 它非负、非增，且 \(|I_U(z)|\le I_U(\Re z)\)。
核心是下列加强步骤。取 \(1.6\le d\le d_{\max}=1.8002\)。若
\[
       I_U(s)\le B e^{\ell(1-d)}
                          \qquad(a^j\le U\le1),                       \tag{6}
\]
则存在与 \(j,U,m\) 无关的固定 \(\Delta>0\)，使 \(d\) 可换为 \(d+\Delta\)，
同时下端换为 \(a^{j-1}\)，\(j\ge1\)。\(a,\gamma\) 的共同选择见第 5 节。

## 1　先在实轴上取出能量预算

令 \(y=d/(4s)\in(.49,.57)\)。由 (6) 可在实点本身得到
\[
          D_U(y)\le B\exp\{\ell(1-3d/4+o(1))\}.                    \tag{7}
\]
细节如下。在 \(y\) 把 \(t_U E_i>100\ell\) 的项去掉，(3) 的热时 \(t_Uy^\gamma\)
使其总费用至多 \(3B e^{-10\ell}\)。
对其余项沿 \(y\le x\le y+\ell^{-2}\) 保持同一有理标记的实支。
[横轴角度比较](../../2026-12-12/physical-thermal85/ROOTS.md) 的倍率
\(1+O(\ell^{-2})\)，首指数误差乘 \(t_U\) 为 \(o(1)\)，
故 (2) 的每个保留项在整段上至少是起点的 \(1-o(1)\) 倍。
对积分只留这一小段，指数损失为 \(o(\ell)\)，这就给 (7)。
只知道有一个邻点很小会留下依赖 \(U\) 的错位，所以上面保留了确定的 \(y\)。

对每个 \(q\nmid n_{i,X}\) 的编号，用 (4) 和 \(q^3>B e^\ell\)，有
\(t_U E_i\ge\ell(3d/4-o(1))\)。这批编号的总热权也至多为 (7) 的上端，
由 (4) 第二行给出。绝对误差 \(O(m^{-97})\) 和 \(O(m^{-100})\) 足够。
对其中任意 \(k\) 个编号用算术几何平均得
\[
 \frac{t_U}{k}\sum_i E_i
        \ge H_k-o(\ell),\qquad
 H_k=\max\{(3d/4)\ell,\ \log(k/B)+(3d/4-1)\ell\}.                   \tag{8}
\]
这里 \(o(\ell)\) 对 \(k\) 一致。第一项管单个编号，第二项管复长度上的求和尾。

固定 \(U\ge a^{j-1}\)，\(a\le x\le y\)。令 \(U'=Ux/y\)，则
\(a^j\le U'\le1\)。在 \((U',y)\) 与 \((U,x)\) 的空间截面、整数标记和余弦系数完全相同。
热时间由 \(t_{U'}\) 增至 \(t_U\)，比为 \((y/x)^\gamma\)。
故 (8) 在这里的下端乘 \((y/x)^\gamma\)。由 (7) 再逐项收取新增时间给
\[
      D_U(x)\le B\exp\{\ell[1-(3d/4)(y/x)^\gamma+o(1)]\}
                         \qquad(a\le x\le y).                     \tag{9}
\]
真空因子之比至多 \(e^{o(1)}\)。这些估计中先固定 \(a,\gamma\)，最后才取大 \(m\)。

## 2　积分从实点向右的费用

令 \(S\ge s\)。在 \(\gamma\uparrow1/3\) 的极限系数中，(9) 在 \(x\le y\) 上提供的总费用至少为
\[
      \inf_{r>0}\Big\{\frac{3d}{4}r^{-1/3}+\frac{d}{4}(S/s)r\Big\}
              = d(S/s)^{1/4},\qquad r=x/y.
\]
在 \(x\ge y\) 直接使用同一 \(U\) 的 (6)，得到费用
\(d+(S-s)y\ge d(S/s)^{1/4}\)。故在任一固定有限的 \(S\) 段上，
任给 \(\epsilon>0\)，只要参数依次选妥，有
\[
       I_U(S)\le B e^{\ell[1-d(S/s)^{1/4}+\epsilon]}.              \tag{10}
\]
第一段取极小值可放至所有 \(r>0\)，故无需在 \(r=0\) 处作一致的幂比较。
第二段只用上一次积分，不要求把改进的标记下端传到 \(x>y\)。

## 3　用检验函数同时估两份量

记
\[
 B_0=\mathrm B(1/3,1/2),\qquad H=(B_0/\pi)^4/3,\quad
 Z(v)=\frac{H}{B_0}v\int_0^1 r^{-2/3}(1-vr)^{-1/2}\,dr .
\]
沿用 [CONTOUR (C3)–(C5)](../physical-superlinear90/CONTOUR.md) 的单叶域，作正实伸缩
\[
 z=sK Z(v)/H,\qquad K>1 .
\]
本页 \(K\) 只表示这个伸缩数。边界 \(v=u\pm i0,\ u\ge1\) 映成
\[
 z=S(1\pm i\omega),\qquad S=sK u^{2/3},\qquad
 \omega=\frac{2}{B_0}\int_0^{\sqrt{u-1}}\frac{dr}{(1+r^2)^{2/3}} .
\]
取 [ARC](ARC.md) 构造的函数 \(G\)，或在第 4 节的简版取 \(G=0\)。令
\[
 F(z)=d K^{1/4}
    \left[\frac{Z(v)}{H\sqrt v}+\sqrt v\,G(\sqrt{1-v})\right]
                      -\frac2\pi\arcsin\sqrt v .
\]
\(F\) 在正实段为实，跨负实轴变号且纯虚，零点为平方根的奇解析函数。
在两沿有
\[
  \Re F(z)=dK^{1/4}[u^{1/6}+\sqrt u\, f(\sqrt{u-1})]-1>0,
   \qquad f(v)=\Re G(iv).
\]
[ARC](ARC.md) 将证明在任一固定的有限边界段上都有
\[
 |I_U(z)|\le C_\epsilon B\exp[\ell(-\Re F(z)+\epsilon)]             \tag{11}
\]
且可使 \(F(s)>d-1+4\Delta\)。\(G=0\) 时 (11) 就是 (10)。

取 \(K\) 近 1，使 \(sK<3\)，用下式消去负实轴跳跃并压住无穷端
\[
 {\cal T}(z)=
    \frac{\exp\{\ell(a z-\eta\sqrt{3-z})\}}{(1-z/3)^2}
        [1+\cosh(\ell F(z))],\qquad \eta>0 .
\]
对负实数也有 \({\cal T}\ge0\)。沿上述边界取足够高的有限段，再把两尾接成竖线，记所得从下到上的路径为 \(\Gamma\)。
有
\[
 \left|\int_\Gamma {\cal T}(z) I_U(z)\,dz\right|
  + \left|\int_\Gamma \frac{{\cal T}(z)I_U(z)}{z-s}\,dz\right|=o(B).
\]
原因如下。\(F=O(1+|z|^{1/4}+\log(2+|z|))\)，在域内无穷远有
\(\Re\sqrt{3-z}\gtrsim |z|^{1/2}\)。令 \(\eta\) 足够小，保留
\({\cal T}(s)\ge c e^{\ell(d-1+3\Delta)}\)。再取足够高的截断使得竖尾上
\(|\Re F|-\eta\Re\sqrt{3-z}<-1\)，尾部可用 (6) 及 \(S>s\)。
在有限段，\(\Re\sqrt{3-z}\) 有严格正最小值，故小的 \(a,\epsilon\) 配合 (11) 给出严格负的指数余量。
\(z-s\) 在整条线上与零分离。按旧文可由内侧逼近有限段。

由 (5) 有绝对收敛的表示
\[
 I_U(z)=\sum_i\frac{e^{a\ell(\lambda_i-z)}}{z-\lambda_i}
            -\sum_j\chi_j\frac{e^{a\ell(\nu_j-z)}}{z-\nu_j}.
\]
两列在 \(a\) 的无符号和都有限，故两种积分均可逐项交换。
向左闭合时 \(e^{a\ell z}\) 恰消去，剩余衰减足够。除 \(2\pi i\) 后的结果分别是
\[
\begin{split}
 &\sum_i{\cal T}(\lambda_i)-\sum_j\chi_j{\cal T}(\nu_j),\\
 &{\cal T}(s)I_U(s)+\sum_i\frac{{\cal T}(\lambda_i)}{\lambda_i-s}
                       -\sum_j\frac{\chi_j{\cal T}(\nu_j)}{\nu_j-s}.
\end{split}
\]
两式中 \(\nu_j\) 项的绝对和均为 \(o(B)\)，因为 \(\nu_j\le o(L^{-2})\)、\(F(z)=O(\sqrt z)\) 于零附近，
在非正轴上余弦有界。第一式和逐项非负性给 \(\sum_i{\cal T}(\lambda_i)=o(B)\)。
第二式中 \(|\lambda_i-s|\ge s-p/b>0\)，故 \({\cal T}(s)I_U(s)=o(B)\)，取得 (6) 的加强版。
这里直接控制了一个正积分，不必再将实谱分成三段。

## 4　只用实误差的版本

取 \(G=0\)。令 \(w>0\) 充分小，\(v_*=1-w^2,\ K=H/Z(v_*)\)，于是 \(v(s)=v_*\)。
由 \(Z/H=1-2w/B_0+O(w^2)\) 得
\[
 F(s)-(d-1)
   =\left[\frac2\pi-\frac{3d}{2B_0}+d G'(0)\right]w+O(w^2).        \tag{12}
\]
这里的展开也适用于 [ARC](ARC.md) 中的 \(G\)。只要
\[
    \frac{\rho}{3-\rho}<s<\frac{4B_0}{3\pi}-1 ,
\]
可在 [README](README.md) 把 \(p-\rho,\ 3-\rho-b\) 和放大率 \(\varepsilon\) 依次缩小，
保持 \(p/b<s\) 及两次 Fourier 的严格余量。取 \(d_{\max}\) 略大于 \(1+s\)，
仍有 \(d_{\max}<4B_0/(3\pi)\)。这使 (12) 的一次系数严格为正，
\(G=0\) 的 (10)–(11) 足够。可以只讨论 \(s>.78\)，较小 \(\rho\) 用更大 \(\rho\) 的推论。
这里没有把实误差的这条门槛当成所有检验函数的必要上限。

## 5　有限次数和矛盾

由 (3) 得首轮 (6) 的 \(d=1.6\)。确实
\(\min_{x>0}\{x^{-1/3}+s x\}=(4/3)(3s)^{1/4}>1.6\)，而 \(x\ge1\) 用
(5) 在 1 的无符号和、\(\lambda_i<s\) 的严格余量及 \(1+s>1.6\)。
选 \(w,\Delta\) 使 (12) 在整个 \(d\) 段有第 3 节的余量，再减小 \(\Delta< (d_{\max}-1-s)/2\)。
取 \(N\) 为使 \(1.6+N\Delta>1+s\) 的最小整数。选定 \(\eta\)、路径高度、(11) 所需的误差余量，
然后取 \(a\) 充分小、\(\gamma\) 充分接近 \(1/3\)，最后取大 \(m\)。
各次只涉及有限多个 \(U\) 区间，边界段上用到的量均有一致估计。

由 \(j=N\) 做到 \(j=0\)，在 \(U=1\) 得 \(I_1(s)=o(B e^{-s\ell})\)。
但在 \(1-1/\ell\le x\le1\)，用 (5) 有
\[
 P_1(x)\ge e^{-p/b}P_1(1)\ge e^{-p/b}B,\qquad |Q_1(x)|=o(B).
\]
仅在这一小段上积分已有 \(I_1(s)\ge c B e^{-s\ell}\)，矛盾。全部放大次数有限，
最后的原盒传递见 [README §4](README.md)。
