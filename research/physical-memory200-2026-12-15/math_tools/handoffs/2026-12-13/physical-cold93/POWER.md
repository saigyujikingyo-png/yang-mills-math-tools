# 三个普通热时长给出压力的正幂判据

在 [DISK](DISK.md) 的同一张表上，固定 \(L>1\)。
以下各盒空间均为 \(u^3\)，令 \(z(t,x)=\log Z(tu,u,u,u)\)。
取不需要真空归一的非负割线差
\[
 \mathcal D_L(x)=\frac{z(L,x)-z(1,x)}{L-1}-2[z(1,x)-z(1/2,x)] .
                                                                    \tag{P1}
\]
以 \(t\) 变量求斜率。由凸性，使用 [BARE (B2)](BARE.md) 中的 \(D_L\)，
\[
 0\le D_L(x)=M-\frac{\log K-\log K_L}{L-1}
            =\frac{z(L,x)-z(1,x)}{L-1}-\partial_t z(1,x)
            \le\mathcal D_L(x).
\]
任何共同体积项都精确抵消。取偶数空间格数，整数 \(L\)，
三个热时长在同一裸作用上可以同时对齐。
把 \(1/2\) 换成任一固定 \(0<r_0<1\)，并将 2 换成 \(1/(1-r_0)\) 也可以。

**降幂表。** 下表每列独立成立。
\[
\begin{array}{c|rrrrrrr}
 L & 15 &16 &24 &40 &90 &188 &385\\ \hline
 \nu&2047/1024&31/16&3/2&1&1/2&1/4&1/8
\end{array}
\]
若该列的同一实际表满足
\[
            \int_{x-1}^x \mathcal D_L=O(e^{\nu x}),
\]
则 \(b(x),F(x),M(x)=O(e^{\nu x})\)。
也可以两端都取小 \(o\)，或取任意 \(\nu\le\lambda<2\)
并把两端的指数都换成 \(\lambda\)。
如果只求 \(b=o(u^2)\)，对任意 \(L\ge15\)，只需
\[
           \liminf_{X\to\infty} e^{-2X}
                            \int_0^X\mathcal D_L(x)\,dx=0.          \tag{P2}
\]
上述假设都可以换成较弱的 \(D_L\) 版本。
尚未从 Wilson 作用验证 (P2) 或表中任一降幂上端。
正幂上端本身也没有给出共同隙。

## 1　不带冷端假设的递推

固定 \(0<\nu<2\)，取正紧区间 \([c,1]\) 上的边值
\(v(\theta)\) 满足 [DISK](DISK.md) 的 \(r\ge3k>0\)。
沿用 \(\omega,\Psi,\alpha,d,W\) 的记号，定义
\[
 \begin{split}
   S&=4-\nu+(\nu-1)r+3k,\qquad T={\mathbb E}(\Psi v^\nu),\\
   p&=\frac{T-\nu(\alpha-d)}{4-\nu},\qquad
   C=\alpha-p=\frac{S-T}{4-\nu},\qquad
   D=4p-\nu d=\frac{4T-\nu S}{4-\nu},\\
   L_\nu(x)&={\mathbb E}\left[\Psi\int_0^{-\log v}
        e^{-\nu(-\log v-s)} b(x-s)\,ds\right],\\
   P_\nu(x)&=(\alpha-p)F(x)-d b(x)+W(x)+L_\nu(x).
 \end{split}
\]
若
\[
             D>0,\qquad
               S>\left(1+\frac{4-\nu}{L\nu}\right)T,             \tag{P3}
\]
则 \(C>0,\ \nu C(L-1)>D\)，在每个 \(h\ge l\) 有无条件上端
\[
 \boxed{
 c_\nu\,[F(h)+M(h)]\le P_\nu(h)\le
 e^{\nu(h-l)}P_\nu(l)
    +D\int_l^h e^{\nu(h-s)}D_L(s)\,ds ,
 }                                                                 \tag{P4}
\]
其中 \(c_\nu>0\) 可依赖边值。这里 \(D\) 为常数，\(D_L\) 为实际迹的斜率差。
(P4) 右端也可采用 (P1)。

**证明。** 因 \(b(x-s)\ge e^{-4s} b(x)\)，
\[
 L_\nu(x)\ge b(x)\frac{T-{\mathbb E}(\Psi v^4)}{4-\nu}
           = b(x)(p-\alpha+d).
\]
而且由 [KINETIC (53)](../physical-pressure91/KINETIC.md)
把 \(e^{-4s}\) 改成 \(1/(3e^{2s}-3+e^{-2s})\)，可以再多得
\(\delta_\nu b(x)\)，其中
\[
 \delta_\nu={\mathbb E}\left[\Psi\int_0^{-\log v}
 e^{-\nu(-\log v-s)}
 \left((3e^{2s}-3+e^{-2s})^{-1}-e^{-4s}\right)ds\right]>0 .
\]
正性和 [VARIANCE (V2)](VARIANCE.md) 相同，因 \(k>0\)。
故 \(P_\nu\ge C\log K+\delta_\nu b+W\)，由 \(W\ge d M\)
可取 \(c_\nu=\min(C,\delta_\nu,d)\)。

对 \(L_\nu\) 用卷积核两端精确求导，
\[
            L_\nu'-\nu L_\nu=T b-{\mathbb E}[\Psi b(x+\log v)] .
\]
[DISK (D3)](DISK.md) 正好消去第二项。
用 \(F'=4(b-M)\)，由 \(p\) 的选择，右侧剩下的 \(b\) 系数为零，得
\[
 P_\nu'-\nu P_\nu\le 4p M-\nu C\log K-\nu W
                 -(r-3k)(M_r-M)
         \le D M-\nu C\log K
         \le D D_L .
\]
末步用 \(M-D_L\le\log K/(L-1)\) 与 (P3)。积分即得 (P4)。

## 2　证书和极限

在上述每列，使用 [TESTS](TESTS.md) 相同的 256 份平方网格，
在 \(y=\pi-|\theta|\ge1\) 取 \(v=1\)。在各小段中心用第 1 节
的八次式近似 \(\omega\)，记为 \(w\)。
若 \(4-\nu-3w>0\)，以
\[
  \min\!\left(1,
    \left[\frac{3(3-\nu)w}{4-\nu-3w}
             \left(1+\frac{4-\nu}{L\nu}\right)\right]^{1/(4-\nu)}
       \right)
\]
提议边值，否则提议 1。
[power.py](power.py) 把提议夹到 \(10^{-6}\) 的正整数倍。
这个提议来自 (P3) 左边减右边的逐点极大化，只是选值步骤。
\(r,k\) 用正弦和 \(\pi\) 的有理区间，
\(v^\nu\) 用分母 \(10^{20}\) 的逐次平方根和乘积向上取整。
对 (P3) 全用有理数验证，七列第二式的正余量均超过 \(8\cdot10^{-5}\)。
对第一式只需 \(T\ge3\)。
由于余量严格，各列可保持同一组边值，稍降 \(\nu\) 成 \(\nu'<\nu\)。
用 \(\nu'\) 的 (P4) 对每个单位段求和，因
\(e^{\nu'-\lambda}<1\)，即得表中大 \(O\) 和小 \(o\) 的传递。

证明 (P2) 时，用第一列 (P4) 及 \(D_{15}\le D_L\le\mathcal D_L\)。
无条件 \(D_{15}\le M=O(e^{2x})\) 来自
\(M\le b+2[z(1/2,x)-F(x)]\) 及伸盒上端。
沿 (P2) 的子列，先在 \([0,X-H]\) 用此无条件估计，再在
\([X-H,X]\) 用 (P2)。对于任意固定 \(H>0\)，得到
\[
              e^{-2X} b(X)\le C e^{-(2-\nu)H}+o_H(1).
\]
先放开 \(X\) 再令 \(H\to\infty\)。因此
[AREA](AREA.md) 中的 \(A=\lim_{u\to\infty}u^2P(u,\infty^3)=0\)，
(A2) 给全尾 \(b=o(u^2)\)，并由 (A1) 得 \(F=o(u^2)\)。

## 3　任意小的正幂

无需另搜阶梯，也可直接使用 [TESTS](TESTS.md) 的边值。
写 \(P=H/\beta-F/4\)，由 (D4) 和 (V2)，
\[
 P'\le M,\qquad P\ge(q^{-1}-1/4)\log K+(d/\beta)M+(\delta/\beta)b.
\]
用 \(\log K\ge(L-1)(M-D_L)\) 得
\[
 P'\le \lambda_L P+D_L,\qquad
 \lambda_L=\frac1{(q^{-1}-1/4)(L-1)+d/\beta}.
\]
所以任意 \(\lambda>0\)，固定一个
\(L>1+1/(.02029\lambda)\) 时，
\(\int_{x-1}^x\mathcal D_L=O(e^{\lambda x})\) 即给出 \(b,F,M\)
的同幂上端。此处不需要 \(L\) 随 \(x\) 增长。
