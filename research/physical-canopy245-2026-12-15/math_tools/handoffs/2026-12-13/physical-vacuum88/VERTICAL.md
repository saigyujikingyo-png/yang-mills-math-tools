# 不用复 boost 的全谱传递与精确能量核

本页仅用原相平移谱、实 Lorentz 变换、局域平移 Ward 和 [BOOST (B7)、(B8)](BOOST.md)。核心是把实球面的解析平均取在一个复零向量上，并沿角核参数不动的方向求导。无需楔区定理、散射假设、谱密度或额外高点长距估计。

## 一　结论

固定一个原相，或取未选相混合表。记任一实对称光滑紧支撑原场词 \(A\) 的真空向量谱为 \(\nu_A\)，\(E=p^0\)，并用静止自旋二谱 \(\sigma\) 定义
\[
             S_N(1/R)=\int(1+R\sqrt s)^{-N}d\sigma(s).
\]
给定 \(N>6,\ 0<\gamma<1,\ 0<M_0<\infty\)，对充分大 \(R\) 和全部 \(0\le M\le M_0\) 有
\[
 \boxed{\displaystyle
  \int E e^{-RE}\,d\nu_A
    \le C R^2\left[\sqrt{\sigma((0,M^2])}
           +e^{-\gamma RM/2}\sqrt{S_N(1/R)}\right] .}            \tag{V1}
\]
常数依赖原词及所示固定参数，对各相可共同选取。任意复词可拆成两个实对称词，故只改变常数。特别
\[
 \boxed{\displaystyle
   \nu_A\{1/(2R)<E\le1/R\}\le C_A\sqrt{F_N(R)},\qquad
   \Delta_\xi\ge \tfrac12\inf\{\sqrt s:s\in\operatorname{supp}\sigma_\xi\}.
 }                                                               \tag{V2}
\]
第一项与 [第 87 轮 (81)](../physical-stress87/ALLWORDS.md) 的 \(R^\epsilon F_N\) 界可取较小者。第二项恢复同一全隙传递常数。若混合静止自旋二下端正，所有支撑相均有其一半作为共同下界。证明没有从已有上界推出这个下端为正。

## 二　转角在虚时间恰好消失

令 \(D_0>0\) 为稍后固定的足够大常数，对 \(R>2D_0\) 取
\[
          t=D_0/R,\qquad \ell=\sqrt{1-t^2},\qquad
                  \cosh\eta=1/t,\quad\sinh\eta=\ell/t.
\]
先作实验室空间旋转 \(O\)，再作第三轴实 boost \(\Lambda(\eta)\)，得到 \(A_O\)，令 \(v_O=A_O\Omega\)。以第二槽线性的内积写
\[
 \Phi(z,y)=\int_{SO(3)}
    \langle U(Rz e_0+Ry e_1)v_O,v_O\rangle\,dO,\qquad
 G(z)=\frac1R(i t\partial_z-\ell\partial_y)\Phi(z,y)\big|_{y=\ell}.
 \tag{V3}
\]
第一式先在实 \(z\) 上定义，按谱乘子
\(\exp[-iRz(E/t+(\ell/t)(O\mathbf p)_3)+iRy(O\mathbf p)_1]\)
向下半平面延拓。\(t,\ell,\eta\) 在微分中都固定。每个 \(R\) 下有全纯性和实边界连续性。实际上在整个闭下半平面
\[
                         |G(z)|\le 3\int E\,d\nu_A\le C_A .      \tag{V4}
\]
因为 \(tE_{\rm boost}\le E+|\mathbf p|\le2E\)，横动量分量不变，乘子模至多一。实词的共同固定测试半范数界控制一阶能量矩。

在 \(z=-iu\) 处，对原谱的一点 \(p\)，令 \(r=|\mathbf p|\)。球面平均给
\[
  e^{-R u E/t}\sum_{k=0}^\infty
       \frac{\left[R^2 r^2\big((\ell/t)^2u^2-y^2\big)\right]^k}{(2k+1)!}.
\]
可先固定 \(p\)，只对紧球面上的指数幂级数积分，最后按 (V4) 处理谱积分。取 \(u=t,y=\ell\)，括号为零，且其沿 \(t\partial_u+\ell\partial_y\) 的导数也为零。此处 \(i\partial_z=-\partial_u\)。故角平均中所有 \(k\ge1\) 的项连同所用方向的导数同时消失，剩下
\[
                     G(-it)=\int E e^{-R E}\,d\nu_A .           \tag{V5}
\]
这对每个 \(R\) 精确成立，包括空间动量恰为零的部分。没有以近光锥近似替换真实角积分。

## 三　实边界的荷

固定 \(\gamma<\alpha<1\)，再取充分小 \(\delta>0\) 使
\(\alpha+12\delta<1\)。在 \(|x|\le\delta\) 的实边界，以
\(\alpha_{-Rx e_0}(A_O)\) 为近词，以 \(\alpha_{R\ell e_1}(A_O)\) 为远词。原固定词所有支撑可装入 \(\max(|x^0|,|\mathbf x|)\le B\)。由于 \(e^\eta\le2R/D_0\)，选 \(D_0>2B/\delta\) 即使 \(A_O\) 的支撑半径至多 \(\delta R\)。故近词半径至多 \(2\delta R\)，远词中心在 \(\ell R e_1\)，其半径至多 \(\delta R\)。增长的实 boost 没有改变各单词的真空矩。

取时间测试 \(\widehat\phi(\delta R E)\cos(w\sqrt{E^2-M^2})/\cosh(wM)\)，其中 \(w=\gamma R/2\)，\(\phi\) 实、光滑、积分一、支撑在 \((-1,1)\)，并将 \(\delta\) 再取小使 \(\gamma/2+\delta<\alpha/2\)。如 (B8)，支撑半宽至多 \(\alpha R/2\)。平台在空间半径 \((\alpha/2+5\delta)R\) 内为一，到 \((\alpha/2+6\delta)R\) 外为零。对原时间荷，这已覆盖近词的因果交集并与远词类空。

空间荷用沿第一轴快度 \(\pm\delta'\) 的两个实变换后的同一时间荷相减，再除 \(2\sinh\delta'\)。取固定的 \(\delta'>0\) 极小，使 \(e^{\delta'}\le1+\delta\)。近远词逆变换回时间荷标架，近词半径至多 \(3\delta R\)，远词的中心时间偏移至多 \(\delta R\)，中心第一坐标不小于 \(\ell R\)，其支撑半径至多 \(2\delta R\)。因 \(\alpha+12\delta<1\)，充分大 \(R\) 时仍有严格类空裕量。近词与平台边缘的核查需保留较精确的支撑半径 \(2\delta(1+\delta)R\)。两份半径相加后，所需条件是
\[
                         5\delta>4\delta(1+\delta),
\]
选 \(\delta<1/4\) 即成。远词所需 \(\ell>\alpha+11\delta\) 也成立。

由 [BOOST (B8)](BOOST.md) 的同一 Fourier 缩放，两个荷的真空范数均至多为
\[
        C R^2\left[\sqrt{\sigma((0,M^2])}
                       +e^{-\gamma RM/2}\sqrt{S_N(1/R)}\right].
\]
空间项可通过移动近词实施，\(1/R\) 已抵消两项微分产生的尺度。两实系数 \(t,\ell\) 均不超过一。实边界两词类空交换，乘积真空范数平方至多
\(\|A_O^2\Omega\|^2=\|A^2\Omega\|^2\)，
这是四点直接作 Cauchy–Schwarz。用 (B7) 即得
\[
 |G(x)|\le C Y_R,\qquad
 Y_R=R^2\left[\sqrt{\sigma((0,M^2])}
                       +e^{-\gamma RM/2}\sqrt{S_N(1/R)}\right]
                              \quad (|x|\le\delta).              \tag{V6}
\]
以上平台仅用于每个给定 \(R,M\) 的实边界导数，不对平台自身作微分。

## 四　半平面与原相限序

由 (V4)、(V6)，下半平面的两常数引理给
\[
    |G(-it)|\le C Y_R^{p_R},\qquad
      p_R=\frac1\pi\int_{-\delta}^\delta\frac{t\,dx}{x^2+t^2}
                   =\frac2\pi\arctan(\delta/t),\quad
                         1-p_R\le \frac{2D_0}{\pi\delta R}.
\]
可对 \(\log(|G|+\epsilon)\) 取 Poisson 上界后令 \(\epsilon\downarrow0\)。由同一原提取的逐相一致 UV 正窗，
\[
            Y_R\ge c R^{2-N/2} e^{-\gamma RM_0/2}.
\]
因此 \(Y_R^{p_R}\le C Y_R\)，损失只是一项与 \(R,M\) 无关的常数。代入 (V5) 即证 (V1)。这一步解释了选 \(t=D_0/R\) 的必要性，固定虚角对应的严格小于一的幂在本论证中会损失指数率。混合表可在 (V1) 得到后按相积分，用平方根的凹性。无需在混合空间假设唯一真空。

取 \(M=0\)，在 \(1/(2R)<E\le1/R\) 上使用 \(E e^{-RE}\ge e^{-1}/(2R)\)，即得 (V2) 第一项。若单相静止剪切下端为 \(m_2>0\)，任取 \(0<M<m_2\)，则 (V1) 的右端至多 \(C e^{-\gamma M R/2}\)，因为 (B5) 给 \(R^2\sqrt{S_N}\) 有界。正谱说明任意固定词在 \((0,\gamma M/2)\) 没有能量权。由紧支撑场词稠密性，相应全投影为零。先让 \(\gamma\uparrow1\)，再让 \(M\uparrow m_2\)，恢复 (V2)。若只知混合静止下端正，在任一严格类时开窗用静止自旋二的正光滑探针，原词随相连续且相测度满支撑，故各支撑相在同一窗也无权。或直接对每个固定词的有界正能窗探针用同一连续性，将混合结论传给所有相。光锥与零质量累积可由后一种方式同时处理。

阈值到全谱这条证明只对实 boost 后的**局域原词**使用 Ward，取极限时不需要这些词本身一致的任意阶实时间导数界。它没有给出原静止谱在某个质量窗中为零的动力学输入。
