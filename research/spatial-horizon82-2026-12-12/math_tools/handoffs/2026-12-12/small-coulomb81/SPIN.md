# \(C_r\) 与 \(D_r\) 的半室方差

本页证明 [PRICE (D3)](PRICE.md) 在 \(C_r\) 及只检测自旋中心类的 \(D_r\) 上成立，并为 \(D_r\) 的向量类提供分割。取
\[
  \begin{array}{c|c|c|c}
     &\text{正根}&k&Q_s\\ \hline
  C_r\ (r\ge2)&e_i\pm e_j\ (i<j),\ 2e_i&r+1&r(r+1)\\
  D_r\ (r\ge4)&e_i\pm e_j\ (i<j)&r-1&r(r-1)
  \end{array}
\]
采用 [第 79 轮 ORBITS](../small-bridge79/ORBITS.md) 中的实角。度量若为欧氏平方乘 \(\gamma\)，则 \(C_{\rm ad}=4k/\gamma\)。标记 \(J=(1/2,\ldots,1/2)\) 给 \(Q_s=rk\)，在 \(D_r\) 还有末分量反号的标记。写
\[
      y_j=\operatorname{dist}(x_j,2\pi\mathbb Z)\in[0,\pi].
\]
在 \(C_r\) 上中心非平凡步把 \(y\) 换成 \(\pi{\bf1}-y\) 的排列。在 \(D_r\) 上向量步 \(z_v=\exp(2\pi e_1)\) 保持 \(y\) 的多重集，另两步都给 \(\pi{\bf1}-y\) 的排列。这由中心相乘时分别加 \(2\pi e_1\) 或各坐标加 \(\pm\pi\)，再用普通 Weyl 变换和余根周期折回即得。

## 1　控制目标一侧的全部亏损

用 (D1)–(D2)，置 \(f(t)=\Phi(t)/P_0\)，取
\[
  z_j=-\cos y_j,\quad
   u(z_j)=2F_0(2y_j)/J_0-1,\qquad
   d_j^2=1-f(2y_j),\qquad a_*=\frac8{\pi^2}>\frac79.
\]
这里小写 \(z_j\) 只表示实数。\(u\) 为奇函数，在 \([0,1]\) 上严格递增且凸，满足
\[
             a_* z\le u(z)\le z,\qquad
          \frac4{\pi^2} z_j^2\le d_j^2\le z_j^2.                    \tag{D7}
\]
确实在 \(0\le z<1,\ z=-\cos y\) 时
\(u'(z)=4\sqrt{2\Phi(2y)}/(J_0\sin y)\)。
[第 78 轮 CONVEX (C9)](../small-coulomb78/CONVEX.md) 中每项
\(\log(1+A\sin^2 y)/\sin^2 y\) 随 \(\sin^2 y\) 递减，所以 \(u'\) 在此段递增。由 (D2) 上端积分，
\(J_0\le(\pi^2/2)\sqrt{2P_0}\)，故 \(u'(0)\ge a_*\)，另有 \(u(0)=0,\ u(1)=1\)。\(d_j^2\) 的上端由正弦下端得，下端由
\(1-f(2y_j)\ge(1-2y_j/\pi)^2\) 和 \(|\cos y_j|\le|\pi/2-y_j|\) 得。

记
\[
    g_{ij}=2\{f(y_i+y_j)+f(y_i-y_j)\}-f(2y_i)-f(2y_j)
                             \qquad(i<j).
\]
则
\[
  U(x)=k\sum_j\Phi(2y_j)+P_0\sum_{i<j}g_{ij},\qquad
                g_{ij}\ge\max(0,d_i^2+d_j^2-2z_i z_j).             \tag{D8}
\]
恒等式由两行根表分别展开。非负性可按 [第 76 轮 SHAPE (P3)](../small-coulomb76/SHAPE.md) 逐个非负 Fourier 权核对，每项 \(1-\cos(nt)\) 给 \(2(\cos(n y_i)-\cos(n y_j))^2\)。另一个下端只用了
\(f(y_i+y_j)+f(y_i-y_j)\ge1-\cos y_i\cos y_j\)。

在闭半室 \(\sum_j u(z_j)\le0\) 上，设 \(B=\{j:z_j>0\}\)。有
\[
 \boxed{\quad
                \sum_{i<j}g_{ij}\ge(r+1)\sum_{j\in B}d_j^2 .
 \quad}                                                            \tag{D9}
\]
这一步的系数 \(r+1\) 对 \(C_r\) 尤其重要。证明如下。空集显然。否则令
\[
     b=|B|,\quad X=\sum_{B} z_j>0,\qquad
      Y=\sum_{B^c}|z_j|,\qquad R=\max_{B} z_j .
\]
半室条件给
\(Y\ge\sum_{B^c}u(|z_j|)\ge\sum_B u(z_j)\ge a_* X\)。
在 (D8) 中只取至少一端落在 \(B\) 的对，有
\[
  \sum_{i<j}g_{ij}\ge
    (r-1)\sum_B d_j^2+b\sum_{B^c}d_j^2
           +2XY-X^2+\sum_B z_j^2.
\]
因此用 \(d_j^2\le z_j^2\) 后，只须证
\[
        2XY+b\sum_{B^c}d_j^2\ge X^2+\sum_B z_j^2.                  \tag{D10}
\]
分三种情形。

* 若 \(R\le2X/3\)，则 \(\sum_B z_j^2\le5 X^2/9\)。当 \(R\le X/2\) 用 \(RX\)，否则用 \(R^2+(X-R)^2\) 即得。此时 \(2XY\ge2a_*X^2\) 已够。
* 若 \(R>2X/3\) 且 \(B^c\) 每项均有 \(|z_j|\le R\)，由 \(u\) 的凸性和半室条件，
\[
       Y\ge\frac{R}{u(R)}\sum_{B^c}u(|z_j|)
          \ge R+a_*(X-R)\ge R+(X-R)^2/X .
\]
故 \(2XY\ge2XR+2(X-R)^2\ge X^2+\sum_B z_j^2\)。
* 若 \(R>2X/3\) 且 \(B^c\) 有一项 \(|z_j|>R\)，则 \(Y\ge R\)。当 \(b=1\) 已够。否则由 (D7)，
\(b\sum_{B^c}d_j^2\ge 8R^2/\pi^2\ge2(X-R)^2\)，得相同结论。

这证明 (D10) 与 (D9)。当 \(z_j=0\) 时 \(d_j=0\)，可将该项加到 (D9) 右端。

## 2　用一组对角角的分配获得全表权

暂取 \(Q=Q_s\)，令 \(H_s=c Q_sJ_0/2-qT>0\)。在上述闭半室上定义
\[
 \begin{split}
    B_s(y)&=ck\min_{\substack{0\le\lambda_j\le P_0\\
                                  k\sum_j\lambda_j=q}}
                                   \sum_{j=1}^r F_{\lambda_j}(2y_j),\\
    a_q^s(x)&=\min\{H_s,B_s(y)\}.
 \end{split}                                                       \tag{D11}
\]
参数集非空，因为 \(q<Q_s P_0/2\)。在另一侧把 \(y\) 换为 \(\pi{\bf1}-y\)。当 \(\sum u=0\)，两侧都达到平台，因为
\[
    B_s(y)\ge ck\sum_j F_0(2y_j)-qT
                       =c Q_s J_0/2-qT .
\]
故两侧连续拼接且中心不变。在各开半室取常相位，第一侧为一，另一侧为非平凡二次特征值负一。这覆盖 \(C_r\)，也覆盖 \(D_r\) 中 \(\chi_i(z_v)=1,\ \chi_i\ne1\) 的全部情形。

在 \(B_s>0\) 处取一份极小分配。按 \(y\) 的各仿射分片微分，固定参数和式的梯度满足
\[
 \frac{m}{2M}|\nabla B_{s,\lambda}|^2
             = k\sum_j(\Phi(2y_j)-\lambda_j)_+.                    \tag{D12}
\]
这里 \(m c^2/M=1/C_{\rm ad}\)，且 \(C_{\rm ad}\gamma=4k\)。对所有 \(y_j\le\pi/2\)，由 (D6) 得 \(\lambda_j\le\Phi(2y_j)\)。其余 \(j\in B\) 即使 \(\lambda_j>\Phi(2y_j)\)，超额也至多为 \(P_0 d_j^2\)。用 (D8)–(D9) 和 \(k\le r+1\)，得
\[
           \frac m{2M}|\nabla B_{s,\lambda}|^2
                                  \le U(x)-k\sum_j\lambda_j=U(x)-q.
\]
按 PRICE 第 3 节取极小和截平即得 (D3)。在 \(B_s\ge H_s>0\) 的整个平台仍保证 \(U\ge q\)。这里 \(\Phi(2y_j)\) 在 \(D_r\) 中只是分解出的标量项，真正的频率估计将只用原 \(D_r\) 根表。
