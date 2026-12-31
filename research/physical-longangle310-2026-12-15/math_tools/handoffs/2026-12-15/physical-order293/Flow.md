# 直接截断的正核与无向轴上的极限

这是 [Long L3–5、L13](Long.md) 及 [Aligned D2–4](Aligned.md) 在同一频率表上的推论。相邻两步时正核证明用理论高阶作补全。本页在稍长的间隔后**直接将未测高阶全置零**，得到仍为正的有限核。因此允许全部概率输入，含点质量。极限的时间以两路相互作用的总量标记。

## 1　只留实测各阶

取上述任一种方案，要求所有偶阶到 \(J=\lfloor n^{1/4}\rfloor\) 用同样的 \(h\)、段长和几何。记第 \(k\) 段末总自旋最高支的真实积分比为 \(u_\ell(k)\)，\(k\) 取偶数。每段参数 \(\sigma\) 分别取 Long L3 的 \(s\)、L13 的 \(s^{[q]}\) 或 Aligned D3 的 \(qs\)。所有时间都在相邻比已证的半周期内。写
\[
      \tau=(k-i)\sigma,\qquad
      v_\ell(i,k)=\frac{u_\ell(k)}{u_\ell(i)},\qquad
      \epsilon=n^{-5/8}.
\]
对偶 \(i<k\) 和 \(2\le\ell\le J\) 偶数，L4、D3 逐对相加得
\[
                 \log v_\ell(i,k)=-(4\ell-2)\tau+O(\epsilon\tau).
                                                                     \tag{R1}
\]
Long 版本的误差还可改用 \(n^{-3/4}\)。令 \(\Pi_\ell\) 为球谐正交投影，\(\Pi=\Pi_0\)。取实际有限核
\[
                  K_{i,k}=\Pi+
                  \sum_{2\le\ell\le J,\ \ell\ \mathrm{偶}}
                               v_\ell(i,k)\Pi_\ell .                 \tag{R2}
\]
当 \(i=k\) 时另取恒等。对严格递增的三点有精确合成
\(K_{i,k}K_{k,j}=K_{i,j}\)。有限格上不预设时间平移不变。

有数值 \(c>0\)，在充分晚的格，对全部
\[
                          \tau\ge\frac{\log J}{J}                    \tag{R3}
\]
同时有
\[
 K_{i,k}(u,v)\ge c\min(\tau,1),\quad
 K_{i,k}\mathbf1=\mathbf1,\quad K_{i,k}^*=K_{i,k}.
\]
这里核对无向轴的均匀概率 \(\nu\)。特别对任何两个概率输入 \(\lambda,\lambda'\)，有
\[
 D(\lambda K_{i,k}\Vert \lambda' K_{i,k})
         \le(1-c\min(\tau,1))D(\lambda\Vert\lambda').
\]
证明保留是否抽取均匀分量的公共币，再用数据处理。对任意有限正质量输入均有连续非负输出密度。任意二范函数的最大方差比为 \(e^{-12\tau+O(\epsilon\tau)}\)，由 \(\ell=2\) 取得。相对于 \(\nu\) 的熵比至多 \(C e^{-(12-C\epsilon)\tau}\)。这里输入不需截阶。

证明 R3。令 \(P_z\) 为 [Positive 第 4 节](Positive.md) 的偶 Poisson 核，理想转移为
\[
          \mathcal A_\tau=\Pi+e^{2\tau}(P_{e^{-4\tau}}-\Pi).
\]
按 [Fixed H5](Fixed.md) 及大时间的一致收敛，
\(\mathcal A_\tau(u,v)\ge c_0\min(\tau,1)\)。对 \(0<\tau\le1\)，用 R1 和球谐再生核给出
\[
 \|K_{i,k}-\mathcal A_\tau\|_{\infty,\mathrm{核}}
   \le C\epsilon/\tau+
                C e^{-4J\tau}(J/\tau+\tau^{-2}).                    \tag{R4}
\]
前项由 \(C\epsilon\tau\sum_{\ell\ge2}(2\ell+1)e^{-(4\ell-2)\tau}\) 得到，末项是直接丢弃的高阶尾。两项在 R3 范围均为 \(o(\tau)\)，因为 \(\epsilon J^2\to0\)。当 \(\tau\ge1\)，误差至多
\(C\epsilon\tau e^{-(6-C\epsilon)\tau}+C(J+1)e^{-(4J-2)\tau}=o(1)\)。这证明正性。同一估计对去常数核求和，\(\tau\ge1\) 时得
\(\|K_{i,k}-\Pi\|_{\infty,\mathrm{核}}\le C e^{-(6-C\epsilon)\tau}\)，用 Pinsker 得所称熵界。小于一时用收缩性即可。

## 2　极限及其二次型

若考虑的格上 \(\tau\to t>0\)，则 \(K_{i,k}\) 的核在每一固定阶连续导数下均趋于 \(\mathcal A_t\)。确实，旋转方向的每次求导至多多付 \(2\ell\)，在 \(t\) 的紧邻域内得到可和上端。各固定阶由 R1 收敛。这给一族保均匀正半群，
\[
 \mathcal A_t|_{V_\ell} =e^{-(4\ell-2)t}I\quad
    (\ell\ge2\ \text{偶}),\qquad \mathcal A_t\mathbf1=\mathbf1 .
\]
零时刻由球谐稠密得到强连续。也可直接检验 R3 下 \(\tau\to0\) 的强收敛，因为每个固定阶趋一且有一致收缩性。

以球面 Laplace 算子取非正号，在偶球谐多项式上的生成元为
\[
 \mathcal L=-4\left(\sqrt{-\Delta_{S^2}+1/4}-1/2\right)
                      +2(I-\Pi).
\]
逐阶使用 \(\ell(\ell+1)\) 即得。对光滑偶函数有
\[
 \begin{split}
  -\langle f,\mathcal L f\rangle
     &=\tfrac12\iint(f(u)-f(v))^2\,j(u\cdot v)\,d\nu(u)d\nu(v),\\
     j(x)&=4\big[(2-2x)^{-3/2}+(2+2x)^{-3/2}\big]-2
                   \ \ge\ 2\sqrt2-2 .
 \end{split}                                                       \tag{R5}
\]
直接把 \(\mathcal A_t(u,v)\) 对 \(u\ne\pm v\) 除以 \(t\)，再令 \(t\downarrow0\)，得到 \(j\)。对小 \(t\) 用 \((1-z)^2+2z(1\mp x)\) 给分母下端，核除以 \(t\) 后的上端为 \(C(1-|x|)^{-3/2}\)。两点偶函数差的平方为 \(O(1-|x|)\)，球面上可积，于是二次型由支配收敛得到。两项的凸性给最小值在 \(x=0\)。R5 的常数符号与 [Fixed H6](Fixed.md) 的伴随首线障碍是同一核计算的两种结果。

## 3　时间含义

对 Long 的固定距离 \(h\)，每一格付 \(G_D(0,h e_1)/\beta\)。在 \(\beta=O(\log N)\) 的通常尺度，任意固定 \(t>0\) 可用偶格数取到，所需纵向长度约 \(t\beta/G_D(0,h e_1)\)。当 \(h\le n^{3/4}\) 时这点长度占周期的比例趋零。反过来，固定正物理长度一般对应 \(\tau\to\infty\)。因此 \(\mathcal L\) 是两路经独立副本归一与自旋投影后的**颜色比较**的生成元。其第一个非零衰减率六不代表物理质量。R2 的常数通道按保持概率定义，实际独立张量的低自旋支须按 L4 单独核查。

