# 小偏置下端的匹配例与有界速度反查

沿 [V1–6](Strip.md)。对每个给定的 \(T,H,\gamma,A\) 构造一份整数 \(k\) 的概率。它同时服务于全部 \(Q\le T/H,r\bmod Q\)，实角特征函数非负，在 V1 全部节点精确为零。它满足
\[
            \log M\le C R(\Lambda),\qquad
    \limsup_{\Lambda\to0}(D/\gamma)^2\log M\le\pi^2/2.            \tag{V7}
\]
这检验逐参数下端，例子的概率可依赖 \(\gamma\)。§3 再给有限整数重数、硬速度界和指数节点上端的版本。后者将 V7 的 \(d\) 缩短任意预定正量，不能用来检验原 \(d\) 下的锐常数。

## 1　周期化自相关和各余类的费用

取实偶非负函数 \(g\) 支撑在 \([-d/2,d/2]\)。写
\[
   \widehat g(P)=\int_{\mathbb R}g(s)e^{-iPs}\,ds,\qquad
   \nu(k)=|\widehat g(2\pi k/T)|^2/(T\|g\|_2^2).
\]
按周期 \(T\) 的 Parseval 等式，这是概率，实角特征函数 \(\phi(s)=E e^{isP}\) 是归一化周期自相关，故非负，且在 \(\operatorname{dist}(s,T\mathbb Z)\ge d\) 为零。V1 的所有非平凡节点都在此范围。余类质量为 \(1/Q\)。

写 \(S=T/Q\ge H,\ \alpha=r/Q\)，\(P_j=2\pi(j+\alpha)/S,\ j\in\mathbb Z\)。令 \(N_\alpha(f)^2=S^{-1}\sum_j|\widehat f(P_j)|^2\)，则
\[
 N_\alpha(f)=
 \left\|\sum_{n\in\mathbb Z} e^{-2\pi i n\alpha}f(s+nS)
                 \right\|_{L^2[-S/2,S/2]} .
\]
这由先乘 \(e^{-2\pi i\alpha s/S}\) 再取周期 \(S\) 的普通 Fourier 系数得到。特别 \(N_\alpha(g)=\|g\|_2\)，且
\[
 (M-1)\|g\|_2^2
     = S^{-1}\sum_j|\widehat g(P_j)|^2
                  [\cosh(\gamma\min(|P_j|,H))-1].                \tag{V8}
\]
以下在右侧的带权二范数用三角不等式。写 \(g=f{\bf1}_{|s|\le d/2}\)。对 \(f\) 用未截断的双曲余弦，若 \(f\) 在 \(|\Im s|\le\gamma/2\) 全纯并沿水平线充分衰减，移线给带权范数平方的上端
\[
 \tfrac12\sum_{\pm}N_\alpha(f(\cdot\pm i\gamma/2))^2
                                      -N_\alpha(f)^2.             \tag{V9}
\]
对 \(f-g\) 直接用 \(e^{\Gamma/2} N_\alpha(f-g)\) 作范数上端。两项分开后再相加，不能把未截断的双曲余弦用于不连续的 \(g\)。

## 2　压低实角边缘

记 \(q=4\Lambda\)。若 \(q\le e^{-\pi}\)，令
\[
  y=(\gamma/\pi)\log(1/q)=d/2-(\gamma/\pi)\log(4\Gamma),
   \qquad \varepsilon=\gamma/y\le1,
\]
\[
 f(s)=
 \frac{\sqrt{\cos^2(\pi s/(2y))+4\varepsilon^2}\,e^{-q\cosh(\pi s/\gamma)}}
 {(1+e^{(s-y)/\gamma})(1+e^{(-s-y)/\gamma})}.                     \tag{V10}
\]
在 \(|\Im s|\le\gamma/2\)，余弦虚部的模不超过 \(\sinh(\pi\varepsilon/4)<2\varepsilon\)，根号内有严格正实部，取实轴正支。这一小修正保持 \(g\ge0\)，且不改变二阶主项。分母两因子在条带内模均至少为一，若 \(|\Re s|\ge y\)，其乘积的模至少为 \(e^{(|\Re s|-y)/\gamma}\)。双曲余弦在条带内实部非负，边线上为纯虚。

在实段 \(|s|\le y\)，去掉分母和指数后，平方振幅的积分恰为 \(y(1+8\varepsilon^2)\)。两因子给相对损失至多 \(C e^{-(y-|s|)/\gamma}\)，因为 \(q=e^{-\pi y/\gamma}\)。根号内至多 \(C((y-|s|)^2/y^2+\varepsilon^2)\)。故
\[
 \|f\|_2^2\ge\|g\|_2^2
       \ge y(1+8\varepsilon^2-C\varepsilon^3),\qquad
                 \|g\|_2^2\ge c y.                               \tag{V11}
\]
最后一式只取 \(|s|\le y/2\)。两条边线 \(f_\pm(s)=f(s\pm i\gamma/2)\) 在 \(|s|\le y\) 的积分用
\[
  |\cos^2(u+iv)+4\varepsilon^2|
        \le\cos^2 u+\sinh^2 v+4\varepsilon^2
\]
上控。外段的平方振幅至多
\(C[(|s|-y)^2/y^2+\varepsilon^2] e^{-2(|s|-y)/\gamma}\)，积分至多 \(Cy\varepsilon^3\)。于是
\[
      \|f_\pm\|_2^2\le
        y[1+8\varepsilon^2+2\sinh^2(\pi\varepsilon/4)
                                            +C\varepsilon^3].
\]
折回周期 \(S\) 时，\(N_\alpha(f)\) 与 \(\|f\|_2\) 之差以及边线对应的差均至多 \(C\sqrt y\,\varepsilon^4\)。确实 \(|s|\ge S/2\) 时上面指数给各外格二范数之和至多 \(C\sqrt\gamma e^{-S/(4\gamma)}\)，而 \(S\ge H\ge C/\gamma,\ y\le1/2\)。在实轴 \(|s|\ge d/2\) 有
\(q\cosh(\pi s/\gamma)\ge2\Gamma\)，故同一外段估计还给
\[
           N_\alpha(f-g)\le C\sqrt y\,\varepsilon^{3/2}
                                               e^{-2\Gamma}.
\]
将这些估计代入 V8–9，得到
\[
 M-1\le C\varepsilon^2,\qquad
 M-1\le 2\sinh^2(\pi\varepsilon/4)+O(\varepsilon^{5/2})
                        \quad(\varepsilon\to0).                  \tag{V12}
\]
前者对应 V2 的量级。当 \(\Lambda\to0\)，有 \(2y/D\to1\)，后者正给 V7 的常数。

若 \(q> e^{-\pi}\)，取
\[
             f(s)=e^{-s^2/\gamma^2-q\cosh(\pi s/\gamma)}.
\]
在 \(|s|\le c\gamma/\sqrt{1+q}\) 直接积分得
\(\|g\|_2^2\ge c\gamma e^{-2q}/\sqrt{1+q}\)。两条边线用高斯给
\(N_\alpha(f_\pm)\le C\sqrt\gamma\)。外段实轴仍有
\(N_\alpha(f-g)\le C\sqrt\gamma e^{-2\Gamma}\)。于是 \(M\le C\sqrt{1+q}\,e^{2q}\)。该区间 \(R(\Lambda)\) 有固定正下端，故得 V7。

## 3　限制成任意给定的正速度

固定 \(0<\delta<d/2,\ V>0\)。本节先在上述构造把 \(d\) 换成 \(d'=d-\delta\)，得到概率 \(\nu'\) 和特征函数 \(\phi'\)。它在距周期格至少 \(d'\) 处为零。取
\[
 b=\lceil 2T/\delta\rceil,\quad
 N=\left\lfloor\frac{VT^2}{2\pi b}\right\rfloor,\qquad
 K(s)=\left|b^{-1}\sum_{j=0}^{b-1}e^{2\pi i j s/T}\right|^{2N}.
\]
用周期卷积将 \(\phi'\) 换成 \(\phi_*=(K*\phi')/(K*\phi')(0)\)，积分使用普通 \(ds\)。\(K\) 的 Fourier 系数由差分随机游走给出，非负且仅在 \(|k|\le N(b-1)\) 非零。因此 \(\phi_*\ge0\) 对应有限概率，硬支撑满足
\[
                        |P|\le VT.                              \tag{V13}
\]
在 \(\operatorname{dist}(s,T\mathbb Z)\ge\delta\)，\(K(s)\le4^{-2N}\)，用 \(\sin(\pi\|s/T\|)\ge 2\|s/T\|\)。另有
\[
      c/\sqrt T\le \int K(s)\phi'(s)\,ds\le\int K(s)\,ds
                                                \le C/\sqrt T.    \tag{V14}
\]
说明下端。令 \(w=y\) 或 \(\gamma/\sqrt{1+q}\)，按 §2 两个分支选，参数均用 \(d'\)。前一支若 \(\gamma\ge1/\sqrt T\) 则 \(y\ge\gamma\)，否则 \(y=d'/2-O((\log T)/\sqrt T)\)。后一支由
\(q/\gamma^2\le4T\gamma^{-1} e^{-\pi d'/(2\gamma)}\le C T,\ q\ge e^{-\pi}\)
知 \(w\ge c/\sqrt T\)。在 \(|s|\le c w\)，\(g\) 至少为 \(c \|g\|_\infty\)，且 \(\|g\|_2^2\le C w\|g\|_\infty^2\)。后式在第一支用 V11 附近的外段估计，在第二支用 \(\cosh t\ge1+t^2/2\)。因此 \(\phi'(s)\ge c\) 在 \(|s|\le c'/\sqrt T\)。同段 \(K(s)\ge c\) 由余弦二次界得到。上端则在 \(|s|\le T/(2b)\) 用差分均匀量的方差和 \(1-\cos t\ge 2t^2/\pi^2\) 于 \(|t|\le\pi\) 得 \(K\le e^{-cNs^2}\)。在 \(T/(2b)\le |s|\le T/b\) 用分子至多一，分母 \(b\sin(\pi|s|/T)\ge b\sin(\pi/(2b))>1.4\) 于充分大 \(T\)。其余段用分母至少二。即得 V14。

现在 \(\operatorname{dist}(s,T\mathbb Z)\ge d\) 时，卷积只用到距周期格至少 \(\delta\) 的 \(K\)，故 \(\phi_*(s)\le C T^{3/2}4^{-2N}\le e^{-\sigma' T}\)，其中 \(\sigma'>0\) 可依赖 \(V,\delta\)。由 V14，各 \(k\) 的新质量至多为原质量的固定倍数。条件于任何余类后仍然如此，因为两份余类质量分别为 \(Q^{-1}+O(e^{-\sigma'T})\) 与 \(Q^{-1}\)。对非负的 \(\cosh-1\) 使用此比较，得
\[
        \log M_*\le C_{V,\delta}
                  R(\gamma H e^{-\pi(d-\delta)/(2\gamma)}).      \tag{V15}
\]
特别，任意小固定 \(\gamma>0\) 下先取 \(H=T\to\infty\)，偏置的每单位长度对数上端为 \(C_{V,\delta}\gamma e^{-\pi(d-\delta)/(2\gamma)}\)。故 V1 连同实角非负和任意固定正的速度比上端，仍不足以强制偏置有任何固定幂的正下端。此反查中 \(\sigma'\) 已随速度比和 \(\delta\) 固定。

要作有限整数副本，可令 \(\mu=-b_E T,\ b_E>V,\ l=0\)，取 \(\mathcal N=\lceil e^{(a+b_E)T}\rceil,\ a>0\)。每个 \(k\) 先放 \(\lfloor\mathcal N\nu_*(k)\rfloor\) 份，缺数全部放到 \(k=0\)。实角仍非负，因为移回零点只增加余弦和。总变差至多 \(O(T^2/\mathcal N)\)，余类上的截断矩误差至多 \(O(Q T^2e^{VT}/\mathcal N)\)。这比 V15 的尺度小，因 \(\gamma\ge c/T\)。乘 \(e^{iu\mu}\) 不改节点的模。若另取非负首指数，归首能量至少为 \(b_E T>|P|\)。这个例子保留整数、反射和全实角上的非负性，未提供 S8 的同史换基来源、A277.2 或能量斜率窗。不能据此断定这些更强的前提也无法改进 V15。
