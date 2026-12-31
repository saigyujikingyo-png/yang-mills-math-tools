# 真实动量的每个余类都到达同一阈值

使用 [UNIFORM](UNIFORM.md) 的输入，假定 \(\lambda=\lambda_*<\infty\)。
在同一张实形状表上令 \(R\le X_i\le CR\)，\(C\) 固定。
对任意整数 \(q\ge2,\ \mathbf a\in(\mathbb Z/q)^3\)，令
\[
   D_{\mathbf a,q}(\mathbf X)
    =\min\{E_i(\mathbf X):i>k_0,\ \mathbf m_i\equiv\mathbf a\bmod q\}.
\]
第 \(i\) 项按联合平移字符的重数枚举。这里先只需要
[CUBE §1](../physical-shear86/CUBE.md) 的有理字符，使用
[READOUT](../physical-shift87/READOUT.md) 后可按普通整数动量理解。
**零余类也要先去掉前 \(k_0\) 项**。存在 \(A_0,D_0,C_0>0\) 使
\[
 \boxed{\quad
    \left|D_{\mathbf a,q}(\mathbf X)-\lambda\right|
            \le C_0\,\frac{\log R}{s},
    \qquad
    s\ge A_0\log R,\quad 2\le q\le \frac R{D_0s}.
       \quad}                                                    \tag{M1}
\]
特别给任意固定 \(\varepsilon>0\)，有
\[
  \#\{i>k_0:\ |E_i-\lambda|\le\varepsilon\}
                   \ \ge\ c_{\varepsilon,C}(R/\log R)^3 .        \tag{M2}
\]
不同余类的态彼此正交。(M1) 不要求 \(q\) 为素数，
也不要求某个分量的阶达到总阶。若 \(q\) 固定，误差为
\(O_{q,C}(\log R/R)\)，所以任意固定编号 \(j>k_0\)
均有 \(E_j=\lambda+O_{j,C}(\log R/R)\)。

## 一　斜空间上三个矩足以去掉余缝

以下局部步骤先在**有限格**上做。设 \(W\) 为以任一斜空间作截面、
按某个整数步数取幂的正转移，乘同一压强减法对应的标量。
\(W\) 自伴半正定，积分核逐点非负。设 \(U\) 是任一空间格平移，
在该格上有另一个平移 \(V\) 使 \(V^{(k_0+1)!}=U\)。
若
\[
         |\operatorname{Tr}W^j-k_0|\le\eta\quad(j=1,2,3),
\]
则对任一固定整数 \(N\ge2\)，\(\eta\) 充分小时
\[
       |\operatorname{Tr}W^N(U-I)|\le 2(16\eta)^N .              \tag{M3}
\]
写 \(w_i\ge0\) 为 \(W\) 的本征值。由
\(\sum w_i(w_i-1)^2\le4\eta\)，可得
\[
        \sum_{w_i<1/2}w_i\le16\eta,\qquad
        \sum_{w_i\ge1/2}(w_i-1)^2\le8\eta .
\]
后一组项数至多 \(2(k_0+\eta)\)，它和 \(k_0\) 的差为
\(O_{k_0}(\sqrt\eta)\)，由整数性恰等于 \(k_0\)。

若后一组有 \(U\) 的非平凡字符，选一个同时对 \(W,V\) 对角的单位向量
\(f\)。它的 \(V\) 本征值阶数大于 \(k_0+1\)。对
\(T=W/\|W\|\) 用 [HARMONIC §1](../physical-shear86/HARMONIC.md)
的逐点核不等式，\(f_\ell=|f|e^{i\ell\arg f}\) 在
\(1\le\ell\le k_0+1\) 满足
\[
    1-\langle f_\ell,T f_\ell\rangle
         \le\ell^2(1-\langle f,T f\rangle)
         =O_{k_0}(\sqrt\eta).
\]
这些向量的 \(V\) 字符互异，每个字符空间都必须有 \(w_i>1/2\)，
与项数矛盾。所以 \(U\) 在后一组平凡，前一组按正值的 \(N\) 次幂求和
给 (M3)。这里没有把扭迹本身当成正矩。

## 二　任意阶向量平移的误差可以做到任意固定指数

取 \(\lambda/2<\beta<\lambda,\ \lambda<\gamma<2\beta\)。
给任意固定 \(L>\gamma\)，有 \(A,D\) 使
\[
   Z_{\boldsymbol\theta}(s;\mathbf X)
        = k_0+H(Qs;X_1/d_1,X_2/d_2,X_3/d_3)
              +O_L(e^{-Ls})                                    \tag{M4}
\]
对 \(s\ge A\log R,\ 2\le Q\le R/(Ds)\) 一致成立。
这里 \(Q\) 是 \(\boldsymbol\theta\) 的阶，
\(Q_0=1,\ d_j=\operatorname{ord}(Q_{j-1}\theta_j),\
Q_j=d_jQ_{j-1}\)，故 \(Q_3=Q\)。
这里 \(H\) 为 [THRESHOLD](THRESHOLD.md) 中真空归一后去掉前 \(k_0\)
项的普通热尾。

选 \(N\ge3\) 使 \(N\gamma>L\)，并用 [LONG (G1)–(G2)](LONG.md)
记其常数为 \(A_1,M,c\)。取 \(A\) 充分大使
\(\beta(2-A_1/A)>\gamma\)。取 \(D\ge N\) 充分大使
\[
             DA/N\ge M,\qquad c D/N>L .
\]
从左向右处理三轴。某轴 \(j\) 的 \(d_j=1\) 时不动。
否则按 [CUBE (16)](../physical-shear86/CUBE.md) 用
\(u=X_j/d_j\) 作时间，截面第一周期在原时间的分量为
\(Q_j s\)，并带上剩下的平移分量。沿新时间的余缝 \(U\)
是这个斜空间上的真实平移。若以 \(W\) 表示相同截面的
\(u/N\) 时长，原扭迹恰是 \(\operatorname{Tr}W^N U\)。
去掉 \(U\) 并把时长换为 \(j'u/N\) 时，按原轴重读，所得为下一层的扭迹，
新时长为 \(Q_j s\)，刚处理完的空间边变为 \(j'u/N\)，其中 \(j'=1,2,3\)。
其余未处理的分量和边长不变，角度变成原来的 \(Q_j\) 倍。

将所有取样分支以及原长 \(u\) 的分支一起列出，至多三层。
每根已经处理的边至少为 \(R/(NQ)\ge Ds/N\)，每根边均至多 \(CR\)。
叶子处是普通迹，时间 \(Qs\in[2s,R/D]\)，由 (G1)–(G2)
与上述常数选取，其值为 \(k_0+O(e^{-\gamma s})\)。
反向归纳时，三个取样分支的迹给 (M3) 的输入，
所以该节点和保留原长 \(u\) 的普通闭合分支相差
\(O(e^{-N\gamma s})\)。保留原长的分支本身也是
\(k_0+O(e^{-\gamma s})\)，故可继续归纳。最终沿原长的路径用
(G2) 一次即可得到 (M4)。

为避免对任意斜空间另设连续性公理，固定每个 \(R,s,Q,\boldsymbol\theta\)
后在同时对齐的有限格上实施该有限树。全部格点、余缝以及余缝除以
\((k_0+1)!\) 后的位移都是各原边的有理倍数，故可取一个公倍数。
每个叶子的普通实迹和根节点的有理扭迹都沿该子网格收敛。
取叶子误差在目标余量内，先做有限格的 (M3)，最后取极限。
树中最多三个处理步骤，误差常数与 \(Q\) 无关。无需取随 \(R\)
一致的格距，也没有把任意平移根直接放到不对齐的原盒上。

## 三　只对去掉低端后的正热权作 Fourier 反演

在原盒 \(\mathbf X\) 上令
\[
   H_{\boldsymbol\theta}=
         \sum_{i>k_0}e^{-sE_i}\,\chi_i(\boldsymbol\theta).
\]
由 (G1) 的低端平凡性及 \(s\le R/D\)，首指数和前 \(k_0\)
项与常数的差可吸收到 (M4) 的误差。因而对每个非零
\(\boldsymbol\theta\in(q^{-1}\mathbb Z/\mathbb Z)^3\) 都有
\[
            |H_{\boldsymbol\theta}|\le C_1e^{-\gamma s}.
\]
在零平移上 \(H_{\mathbf0}=H(s;\mathbf X)\ge e^{-s d(\mathbf X)}\)。
由 [THRESHOLD (T1)](THRESHOLD.md)，最终
\(d(\mathbf X)\le(\lambda+\gamma)/2\)。增大 \(A\) 使
\(A(\gamma-\lambda)/2>4\)，则
\[
 \sum_{\substack{i>k_0\\\mathbf m_i\equiv\mathbf a\bmod q}}e^{-sE_i}
         = q^{-3}H(s;\mathbf X)+O(e^{-\gamma s})
         \ \ge\ \tfrac12 q^{-3}e^{-s d(\mathbf X)}.               \tag{M5}
\]
这里限制 \(q\le R/(Ds)\) 后可用 \(q^3\le R^3\)。对 (M5) 的左端在
\(s_0=A_1\log R\) 处取 (G1) 的短迹上端，
得
\[
        d(\mathbf X)\le D_{\mathbf a,q}(\mathbf X)
          \le\frac{s d(\mathbf X)+3\log q+\log(4k_0)}{s-s_0}.
\]
再令 \(A\ge2A_1\) 即证 (M1)。取 \(s=A_\varepsilon\log R\)，
\(A_\varepsilon\) 充分大，\(q=\lfloor R/(Ds)\rfloor\)，得到 (M2)。

(M1) 只控制余类中**某个**态，其整数代表元可含 \(q\) 的大倍数。
它本身既没有确定零动量质量，也没有给每个动量的线性下锥。
