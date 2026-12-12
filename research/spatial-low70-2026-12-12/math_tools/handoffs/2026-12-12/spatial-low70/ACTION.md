# 原作用的两个检验和谱窗

本页写 \(\mathscr S=\sum_p(1-\operatorname{ReTr}\rho(U_p)/\dim\rho)\)，几何面共有 \(6N\) 个。它与真空归一对数热迹 \(S\) 不同。所有无穷体积结论指同一普通周期配分的体积极限。

## 1　单面平均和可微精度

取 \(\min_i l_i\ge c\sqrt\beta\)，其余边任意大。固定同一组整数周期，用 [BULK (23)](BULK.md) 在 \(\beta\) 与 \(\beta\pm h\) 比较，其中 \(0<h<1\) 固定。按每格计，差分中形状项与群常数精确消失，截距变化为 \(O(h/(\beta N))\)。每格余项 \(o(\beta^{-2})\) 在此族上一致。因原对数配分按 \(\beta\) 凸，取割线再令 \(h\downarrow0\) 得
\[
    \frac{E_\beta\mathscr S}{6N}
      =\frac{d}{4\beta}
                +\frac{c_G^{(1)}}{6\beta^2}+o(\beta^{-2}).          \tag{28}
\]
即使 \(N\) 随 \(\beta\) 变化，取割线时也不得换盒。式 (22) 给 \(f_\infty\) 两侧导数的负六分之一同样的展开。对立方等边盒，(28) 适用于每个单面。长方盒只断言按六个方向的算术平均。不能根据这一步识别 \(\beta^{-3}\) 系数，因为割线误差尚不能降至该阶。

## 2　固定比例盒中的涨落

若 \(N/\beta^2\to v>0\) 且所有周期除以 \(\sqrt\beta\) 留在正紧区间，令
\[
   D_\beta=\mathscr S-N(3d/(2\beta)+c_G^{(1)}/\beta^2).
\]
对每个固定实数 \(h\)，配分恒等式给
\[
 \log E_\beta e^{h D_\beta}
 = F_{\beta-h}-F_\beta
      -hN(3d/(2\beta)+c_G^{(1)}/\beta^2)
       \ \longrightarrow\ 3dv h^2/4.                             \tag{29}
\]
用同一 \(\Phi(l)\) 并保留 \(\beta-h\) 里的二阶项后，这个差的误差为 \(o(1)\)。因此 \(D_\beta\) 趋于方差 \(3dv/2\) 的中心正态，所有固定阶矩也收敛。证明可以先由正负倾斜得紧性，再用更大实参数得一致可积及变换唯一性。这里是整个原格作用的真实涨落，区别于换元后对数似然 \(R_m\) 的涨落。没有用一个渐近式逐项二次求导。

圆群通常一维表示下，\(c_G^{(1)}=3/16\)，取自 [ABELIAN](../spatial-third69/ABELIAN.md) 的横向投影对角值 \(1/2\) 和六个方向的 Gaussian 四次矩。因而面亏损的首两项为
\(1/(4\beta)+1/(32\beta^2)\)。若把所有六种面的曲率当作独立自由标量，这两项都不对。

## 3　真空归一的固定能窗

令 \(m\to\infty,\ m=O(\sqrt\beta)\)，\(L_i/m\to a_i>0\)。在 [SPECTRUM (C15)](../pressure-ghost68/SPECTRUM.md) 中把 \(m=o(\sqrt\beta)\) 换成以上条件并允许奇空间周期，该结论仍然成立。因为 (20) 已对原首值归一，直接按 \(K>0\) 的倾斜测度取 Laplace 变换和固定窗极限。特别对 \(0<E\le2\pi/\max_i a_i\)，
\[
 e^{-H_\beta-C_G}\#\{j:\ m\log(\lambda_0/\lambda_j)\le E\}
    \longrightarrow
        \frac{(\prod_i a_i)^{d/2} E^{3d/2}}{\Gamma(1+3d/2)}.        \tag{30}
\]
靠近零的这一段没有非零动量振子的阈值。因 \(H_\beta\to\infty\)，任意固定前若干个激发的 \(m\log(\lambda_0/\lambda_j)\) 都趋零。它们可包含全局电通量态，本式没有辨认局域场投影。尤其对于指定对数轨迹，\(ma\to0\)（此处 \(a\) 是格距），不能由此推断物理能量趋零。
