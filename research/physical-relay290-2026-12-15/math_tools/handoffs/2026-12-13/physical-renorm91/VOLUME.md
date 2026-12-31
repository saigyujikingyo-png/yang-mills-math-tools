# 四重交换子体积的精确阶

[SLICE (L8)](SLICE.md) 中的 \({\cal M}\) 只需要固定倍数稳定性就可推到压强。这里另证
\[
             {\cal M}(\epsilon)\asymp
       \epsilon^{-D}\big(1+\log(1/\epsilon)\big)^{\mathbf1_{D=3}},
                         \qquad 0<\epsilon\le1 .                  \tag{W1}
\]
用到的是原群的实 Lie 代数单性、非阿贝尔性和不变正定内积，不需要对不连通群的交换元作分类。

## 1　紧 Lie 代数的环带估计

对带不变正定内积的紧 Lie 代数 \(\mathfrak a\)，把 \(C(Y)\) 定义为六个 Lie 交换子的平方和开方，记
\[
 V_{\mathfrak a}(r)=\operatorname{vol}\{|Y|\le1,\ C(Y)\le r\},
                           \qquad Y\in\mathfrak a^4 .
\]
设维数为 \(d\)，中心维数 \(z\)。先证 \(0<r\le1\) 时
\[
 V_{\mathfrak a}(r)\le C r^{2(d-z)}(1+|\log r|)^{d-z}.              \tag{W2}
\]
中心与其正交补构成正交直和的理想，因为不变内积给
\([\mathfrak a,\mathfrak a]^\perp=\mathfrak z(\mathfrak a)\)。正交补无中心，所以只需对无中心代数按维数归纳，零维平凡。

在 \(1/2\le|Y|\le1\) 中固定一个交换四元组 \(X\)，令其共同中心化子为 \(\mathfrak h\)，维数 \(k<d\)，中心维数 \(z_h\)。由同一内积可将变分分为
\[
 ([u,X_i])_i,\qquad \mathfrak h^4,\qquad W ,
\]
其中 \(u\in\mathfrak h^\perp\)，\(W\) 为前两者的正交补，维数 \(3(d-k)\)。用 \(\exp(\operatorname{ad}u)(X+Z+w)\)，\(Z\in\mathfrak h^4,\ w\in W\)，作局部坐标。交换子的微分由两两交换的 \(\operatorname{ad}X_i\) 的外积给出，故在 \(W\) 单射，像垂直于 \(\mathfrak h^6\)。当 \(w=0\)，交换子为 \(([Z_i,Z_j])_{i<j}\) 再施同一旋转。取足够小邻域，先逆旋转再投影到上述微分的像，得到 \(|w|\le C r\)，继而 \(C(Z)\le Cr\)。反向，\(|w|\le c r,\ C(Z)\le c r\) 保证 \(C(Y)\le r\)，其中 \(c\) 可依赖图。有限个邻域覆盖环带中全部交换四元组，其余紧集不贡献充分小的 \(r\)。

由归纳假设，单个图贡献至多
\[
             C r^{3(d-k)+2(k-z_h)}(1+|\log r|)^{k-z_h}.
\]
\(\mathfrak z(\mathfrak h)\) 在 \(\mathfrak h^\perp\) 上通过伴随生成元忠实作用，否则核中非零元会在 \(\mathfrak a\) 中心。两两交换的实斜对称算子可同时分解为若干实二维转动平面与不动空间，故
\[
                         d-k\ge 2z_h .                            \tag{W3}
\]
所以幂次至少为 \(2d\)。将整球分成半径 \(\rho=2^{-j}\) 的环带，至 \(\rho\asymp\sqrt r\) 为止。每一带先乘 \(\rho^{4d}\)，再在单位环带用 \(r/\rho^2\)。内球体积 \(O(r^{2d})\)，外带各付 \(C r^{2d}(1+|\log r|)^{d-1}\)，即得 (W2)。

## 2　单 Lie 代数的等号情形

设 \(\mathfrak a\) 单且非阿贝尔。对任意真子代数 \(\mathfrak h\)，(W3) 的证明仍成立。若等号成立，\(\mathfrak h^\perp\) 恰为 \(z_h\) 个二维平面 \(P_i\) 之和，非零转动权 \(\alpha_i\) 在中心对偶空间线性独立。与全部这些转动对易的斜对称算子只在各平面内分别转动，因此形成阿贝尔代数。\([\mathfrak h,\mathfrak h]\) 在 \(\mathfrak h^\perp\) 上作用为零，故它是 \(\mathfrak a\) 的真理想，只能为零。于是 \(\mathfrak h\) 阿贝尔。

在复化代数中，\(\mathfrak h\) 的权只有 \(0,\pm\alpha_i\)，为简洁略去 \(\mathrm i\)。括号使权相加。由线性独立，\(i\ne j\) 时 \([P_i,P_j]=0\)，且 \([P_i,P_i]\subset\mathfrak h\)。后者是一条非零直线，因为取该平面正交基，以不变内积与一个转动它的中心元配对即得非零。Jacobi 恒等式给 \([[P_i,P_i],P_j]=0\) 对所有 \(j\ne i\)。因此 \(P_i+[P_i,P_i]\) 是三维非零理想，单性强制 \(d=3\)。

所以 \(d>3\) 时，环带中每个图的幂次至少 \(2d+1\)，吸收有限次对数后还可取 \(2d+1/2\)。在第 1 节的缩放求和中多出因子 \((r/\rho^2)^{1/2}\)，总和有界。内球下端取 \(|Y|\le c\sqrt r\)。得到
\[
                    V_{\mathfrak a}(r)\asymp r^{2d}
                                      \qquad(d>3).                 \tag{W4}
\]
三维时不变内积下 \(\langle[X,Y],Z\rangle\) 是非零交替三形式，故两向量交换当且仅当线性相关。环带交换组的中心化子均为一维，环带上界 \(Cr^6\)。反向选环带内部一个非零交换组，局部坐标中 \(C(Z)=0\)，仅要求 \(|w|\le cr\)，便有下界 \(cr^6\)。缩放环带求和得到
\[
                    V_{\mathfrak a}(r)\asymp r^6(1+|\log r|)
                                      \qquad(d=3).                 \tag{W5}
\]

## 3　回到群图

对固定半径和每个 \(\mathfrak k_a\) 的积分，把 (L8) 的指数改成指示 \(C(Y)\le\epsilon\) 仅付固定倍数。下端直接，反向按 \(m\epsilon\le C(Y)<(m+1)\epsilon\) 分层，缩放 \(Y\) 得体积增加至多 \((m+1)^{2k_a}\)，乘指数尾可和。半径 \(\delta_a\) 是固定正数。

若 \(\mathfrak k_a=\mathfrak g\)，由 (W4)–(W5) 得到 (W1) 的阶，且单位图保证至少一项。若为真子代数，用 (W2) 后该项至多
\[
        C\epsilon^{-(k_a+2z_a)}
                       (1+|\log\epsilon|)^{k_a-z_a}.
\]
当 \(D>3\) 时，\(k_a+2z_a<D\)。当 \(D=3\) 时，真子代数至多一维，由交替三形式可见，故 \(k_a=z_a\)。有限求和即证 (W1)。

