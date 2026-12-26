# 裸位移下，粗场和真实热谱的积分连续性

固定原盒 \(R=R_p\) 及有限 \(A>0\)。对 \(h\in[-A,A]\)，记 \(\rho_{N,i,h}\) 为 [OFFSET](OFFSET.md) 的真粗层 \(X_i\) 全场律。记
\[
 \Lambda_{N,h}=(e^{-RE_j/2}/\sqrt{\mathscr Z(R;R^3)})_{j\ge1},
             \qquad 0=E_1\le E_2\le\cdots .
\]
采用原 \(R^4\) 上 \(B^0_{N,p}+h\) 的裸作用，有限秩后补零。极限 \(\Lambda_h\) 用 **同一固定 \(p\)** 的热表。对 [THERMAL §1](THERMAL.md) 的联合表先补偿 \(D_{\infty,p}(\bar\beta)\)，相同结论成立，因为以下区间可以任意大。

写 \({\cal H}(\mu,\nu)=\|\sqrt{d\mu}-\sqrt{d\nu}\|_2\)。有固定有限 \(C_1\)，在充分高的 \(i\)、\(N>i\)、\(0<\delta\le1/2\) 上，
\[
 \begin{split}
 \int_{-A}^A {\cal H}(\rho_{N,i,h},\rho_{N,i,h+\delta})\,dh
 &\le C_A\delta\big((Rd_i)^4b_i^3+\log(1/\delta)\big),            \tag{J1}\\
 \int_{-A}^A \|\Lambda_{h+\delta}-\Lambda_h\|_{\ell^2}\,dh
 &\le C_{A,R}\delta^{1/9}(1+\log(1/\delta))^{C_1}.               \tag{J2}
 \end{split}
\]
(J1) 亦适用于粗层任意固定读数。右边系数中没有顶层 \(d_N\)。这与 [G2](SINGULAR.md) 对保留全部顶层坐标时的下端不同。(J2) 还给 \(S_h(R;R^3)\) 的同阶积分变化，以及任意固定 \(t\ge R\) 的 \(S_h(t;R^3)\) 的同阶积分变化。各常数未在 \(R\to\infty\) 中作一致化。

## 1　实正多项式密度的长度

设 \(p(h,\omega)\) 关于 \(h\) 是次数至多 \(m\) 的实多项式，系数为有界可测函数，\(\omega\) 的参考测度是概率。在 \([-a,a]\) 上逐点严格正。则归一平方根密度
\[
 r_h(\omega)=\frac{\sqrt{p(h,\omega)}}{(\int p(h,\omega)\,d\omega)^{1/2}}
\]
作为 \(L^2\) 单位球内曲线，整段长度至多 \(2\pi m\)，与 \(\inf p\) 无关。

代 \(h=a\cos\theta,\ 0\le\theta\le\pi\)。对每个 \(\omega\)，正三角多项式可写成 \(|Q_\omega(e^{i\theta})|^2\)，\(Q_\omega\) 次数至多 \(m\)。具体地，按最高实际频率 \(k\) 分层，把 Laurent 多项式乘 \(z^k\)。各根以倒数共轭配对，无单位圆根，取内部 \(k\) 个根的首一多项式，模平方与原三角多项式相差正倍数，在 \(z=1\) 修正即可。内部根的幂和由单位圆的对数导数积分给出，故系数可测。各系数的模由圆上 \(|Q_\omega|=\sqrt p\) 的最大值上控，属于 \(L^2\)。

以 \(q(\theta)\) 表示值为 \(Q_\omega(e^{i\theta})\) 的复 \(L^2\) 向量，视作实 Hilbert 向量。它在至多 \(2m+2\) 维的实空间内。归一为 \(v=q/\|q\|\)。取该空间的标准高斯向量 \(G\)。除零概率外，\(\langle G,q(\theta)\rangle\) 是非恒零实三角多项式，整圈至多有 \(2m\) 个零点。任意有限分割中，\(G\) 在相邻两向量上点积异号的概率为二者夹角除以 \(\pi\)，由二维旋转对称立得。故这些夹角的和至多 \(2\pi m\)。弦长不超过夹角，逐点取绝对值是收缩，得 \(r_h=|v|\) 的长度上端。对任意长度为 \(L\) 的曲线，位移 \(\delta>0\) 引起的距离在所有可用起点上的积分至多 \(\delta L\)，对弧长测度换积分次序即可。

## 2　剥去真空标量后使用长度界

取 \(a=A+2\)，提高 \(i\) 下端，使 [I3](OFFSET.md) 在以 \(0\) 为心、半径 \(2a\) 的复盘适用。写 \(B=C(Rd_i)^4b_i^3\)。在此盘，剥去标量后的 \(W\) 上确界至多 \(e^B\)，实段分母 \(Z^\flat\ge e^{-B}\)。实段 \(W\) 非负。令 \(\epsilon=\delta^2 e^{-B}/100\)。按 Cauchy 余项，取
\(m\le C(B+1+\log(1/\delta))\)
即有泰勒多项式 \(T_m\) 在 \([-a,a]\) 的场上确界误差 \(\le\epsilon\)。取 \(p=T_m+2\epsilon\)。于是 \(p\ge\epsilon\)，且
\[
 \left\|p/\int p-W/Z^\flat\right\|_1\le6\epsilon e^B .
\]
平方根距离至多右边的平方根。对积分两端各替换一次，再用第 1 节即得 (J1)。条件期望或读数的边缘只减小平方根距离。整个曲线论证没有对单个气体项要求正号，也不需要对整个复盘上的归一密度作估计。

## 3　回到相隔半圈的实际热谱

在 [PLANES (P1)–(P7)](../physical-real89/PLANES.md) 的壳中选用 [UV (U2)–(U3)](../../2026-12-12/physical-axis84/UV.md) 的弧长，保留半径 \(r_j\) 和 \(\rho_j=r_j/100\)。该选择已经核过 \(r_j\) 和壳宽的比、顶层读锥、保护 \(b_j^{301}\) 和几何尾。因此
\[
        E_i+v_i\le C_R b_i^C/d_i,\qquad
        \|\widehat H_0-\widehat H_i\|_2
                            \le C_R b_i^C/\sqrt{d_i}.
\]
同一有限位移段上一致性见 [THERMAL §1](THERMAL.md)。\(H_i\) 的核是对应两条粗带联合密度的非负平方根，\(H_0\) 的奇异值向量恰是 \(\Lambda_{N,h}\)。按 Hilbert–Schmidt 奇异值距离不超过算子差的 Hilbert–Schmidt 范数，逐个 \(h\) 用上式，再以 \(H_i(h+\delta),H_i(h)\) 在同一粗带空间上比较。这里未把依赖 \(h\) 的嵌入彼此等同。后一距离由 (J1) 上控，故
\[
 \int_{-A}^A\|\Lambda_{N,h+\delta}-\Lambda_{N,h}\|_2\,dh
 \le C_{A,R}\left(\delta d_i^4 b_i^3+\delta\log(1/\delta)
                                         + b_i^C d_i^{-1/2}\right).
\]
取 \(N\to\infty\) 后选 \(d_i\ge\delta^{-2/9}\) 的首个可用层，\(L_{i-1}\le\log b_{i-1}\) 给取整损失至多固定对数幂。得到 (J2)。

最后 \(\Lambda_{h,1}\) 在固定紧段有正下端。用
\[
   S_h(t;R^3)=
     \log\!\left(\sum_j \Lambda_{h,j}^{\,2t/R}\right)
                              -(2t/R)\log\Lambda_{h,1}.
\]
对 \(2t/R\ge2\)，右边在这些单位向量上为 \(\ell^2\) Lipschitz，前项分母以首项下控，幂和差用 Cauchy 估计。得到所述热迹结论。不能把这里的 \(R\) 依赖常数当作热力学极限的控制。
