# \(B_r\) 和 \(D_r\) 的向量标记

用 [PRICE](PRICE.md) 和 [SPIN](SPIN.md)。此处 \(B_r\) 取 \(r\ge2\)，\(D_r\) 取 \(r\ge4\)。向量标记为 \(J=e_1\)，相应中心步为 \(z_v\)。前者的正根为 \(e_j,e_j\pm e_k\ (j<k)\)，后者没有单根 \(e_j\)。故
\[
 Q_v=
 \begin{cases}
    4r-2 & B_r,\\
    4r-4 & D_r .
 \end{cases}
\]
在 \(D_r\) 有 \(Q_v\le Q_s\)。本页处理 \(\chi_i(z_v)\ne1\) 的情形，取 \(Q=Q_v\)。由 [CONE (A1)–(A2)](../small-coulomb79/CONE.md) 及 [ORBITS](../small-bridge79/ORBITS.md)，闭室为
\[
  x_1\ge\cdots\ge x_{r-1}\ge |x_r|,\qquad x_1+x_2\le2\pi,
 \quad\text{且 }B_r\text{ 还要求 } x_r\ge0 .
\]
中心步 \(z_v\) 将 \(x_1\) 换成 \(2\pi-x_1\)，在 \(D_r\) 另把 \(x_r\) 反号。确实先减 \(2\pi e_1\)，再用允许的普通 Weyl 反号就回到闭室。故
\[
        y_j=\operatorname{dist}(x_j,2\pi\mathbb Z),\qquad
            \pi\ge y_1\ge\cdots\ge y_r\ge0
\]
在该步下逐项不变。

## 1　每对根用一份参数

记 \(p=y_1\)，并对每个 \(j\ge2\) 定义
\(v_j^\pm=p\pm y_j\in[0,2\pi]\)。
在 \(B_r\) 取索引集 \(I=\{1,\ldots,r\}\)，在 \(D_r\) 取 \(I=\{2,\ldots,r\}\)。令
\[
 \begin{split}
 B_v(y)&=2c\min_{\substack{0\le\lambda_j\le P_0,\ j\in I\\
                                        2\sum_{I}\lambda_j=q}}
        \left\{
             1_{\{1\in I\}}F_{\lambda_1}(p)
             +\sum_{j=2}^r
                [F_{\lambda_j}(v_j^+)+F_{\lambda_j}(v_j^-)]
        \right\},\\
        H_v&= c Q_v J_0/2-qT,\qquad a_q^v=\min\{H_v,B_v(y)\}.
 \end{split}                                                       \tag{D13}
\]
带指示的单项在 \(D_r\) 中整个省去。由 \(q<Q_v P_0/2\)，参数集非空。若 \(p=\pi\)，两角之和为 \(2\pi\)，一对的原函数和为 \(F_{\lambda_j}(2\pi)\)。单根项若有，等于 \(F_{\lambda_1}(2\pi)/2\)。由 (D2)，
\[
             B_v(y)\ge cQ_vJ_0/2-2T\sum_I\lambda_j=H_v .           \tag{D14}
\]
这保证跨过 \(x_1=\pi\) 的平台。

当 \(B_v>0\) 时固定任一极小分配。对和式微分，各仿射片中的 \(v_j^\pm\) 对应同一张向量标记的正向跨根表，允许坐标反号等距变换。其根平方和算子至多为 \(C_{\rm ad}I/2\)，因为包含它的全部正根恰给这个算子。故由 \(mc^2/M=1/C_{\rm ad}\)，
\[
     \frac m{2M}|\nabla B_{v,\lambda}|^2
                    \le2\sum_\nu(\Phi(v_\nu)-\lambda_{j(\nu)})_+ .
                                                                    \tag{D15}
\]
右侧含全部跨根，单根若有则 \(v_\nu=p\)。\(U(x)\) 在这些角上给 \(2\sum_\nu\Phi(v_\nu)\)，内部角留作额外下端。单根处 (D6) 给 \(\lambda_1\le\Phi(p)\)。凡 \(v_j^+\le\pi\)，(D6) 也给 \(\lambda_j\le\Phi(v_j^+)\)。这两类都已在 \(U\) 减去 (D15) 时各贡献 \(2\lambda_j\)。

## 2　越过 \(\pi\) 的费用

只剩下 \(v_j^+>\pi\) 的组。此时 \(p>\pi/2\)，且
\(2\pi-v_j^+\ge\pi-y_j\)。因此
\[
  (\lambda_j-\Phi(v_j^+))_+
        \le P_0-\Phi(\pi-y_j)
        \le P_0(1-\cos y_j)/2 .                                    \tag{D16}
\]
在 \(B_r\)，每组另有不重复的内部短根 \(e_j\)，由 (D2) 有
\(\Phi(y_j)\ge P_0(1-\cos y_j)/2\)，每份费用得到支付。于是 (D15) 不超过 \(U-q\)，并且 \(U\ge q\) 在整个平台成立。由 PRICE 第 3 节得到 (D3)，相位在 \(x_1<\pi\) 和 \(x_1>\pi\) 上分别取 \(1,-1\)。

在 \(D_r\)，先限于 [SPIN](SPIN.md) 的起点半室
\[
                 \sum_j u(-\cos y_j)\le0.
\]
写 \(d_j'=\cos y_j\)。由 (D7)，\(\sum d_j'\ge-r/5\)。所有内部正根按指标对 \(2\le j<k\le r\) 分组，各组由 (D2) 给
\[
    \Phi(y_j+y_k)+\Phi(y_j-y_k)
                           \ge P_0(1-d_j'd_k').
\]
每组向两个指标各分一半。若第 \(j\) 个指标需要 (D16) 的费用，就有
\[
        \sum_{\substack{k\ge2\\k\ne j}}(1-d_j'd_k')\ge1-d_j'.     \tag{D17}
\]
若 \(d_j'\ge0\)，逐项都达到右边。若 \(d_j'=-v<0\)，由 \(p>\pi/2\) 知 \(d_1'\le0\)，其余 \(d_k'\) 的和至少为 \(v-r/5\)，左边至少为
\(r-2+v(v-r/5)\)。
它与 \(1+v\) 之差在 \(r\ge4,\ 0\le v\le1\) 时至少为
\(1-9v/5+v^2>0\)。(D17) 因而成立。乘 \(P_0/2\) 即支付 (D16)，未把内部根重复计入。故在此半室内也有 (D15) 不超过 \(U-q\)。

## 3　\(D_r\) 的四个中心

令 \(z_s\) 为任一自旋中心步。若 \(\sum u>0\)，先用 \(z_s^{-1}\) 将场送到起点半室，再用 \(a_q^v\)。若换另一自旋中心步，两结果只差计算前的一次向量中心变换，所以值相同。记该分片函数为 \(\widetilde a_q^v\)，在 \(\sum u=0\) 时先用起点半室的公式。由 \(Q_s\ge Q_v\)，(D11) 的 \(H_s\ge H_v\)，所以定义
\[
                a_q=\max\{\widetilde a_q^v,\min(H_v,a_q^s)\}.
                                                                    \tag{D18}
\]
在 \(\sum u=0\) 处，\(a_q^s=H_s\)，故两侧都以 \(H_v\) 接合。\(U\) 在中心平移下不变，(D11) 和 (D15)–(D17) 在各自使用的半室给 (D3) 的局部估计，再用 PRICE 第 3 节拼接。这包括 \(D_4\) 的 \(H_s=H_v\) 情形。

为定义相位，取开集
\(\mathcal C=\{\sum u<0,\ x_1<\pi\}\)。
四个中心平移 \(z\cdot\mathcal C\) 两两不交，因向量步交换 \(x_1\) 的两侧并保持 \(\sum u\)，两个自旋步都改变 \(\sum u\) 的符号。未覆盖的点必在 \(\sum u=0\) 或某个 \(x_1=\pi\) 的中心平移上，均在平台。取 \(D_i=\overline{\chi_i(z)}\) 于 \(z\cdot\mathcal C\) 即可。这一构造也允许 \(r\) 为奇数时的四阶特征。
