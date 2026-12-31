# 两轮素数分开选择后的能窗系数

沿用 [ACTIVE](ACTIVE.md) 的量词和 \(K,M_{xy},M\)。以下的 \(\log\) 都是自然对数，令 \(L=\log m\)。

**定理。** 当 \(m\) 绝对充分大且 \(\log K\le m/L^2\) 时，对任一目标 \(n_{i,x}\ne0,\ x=E_i/m\le2L\)，有
\[
 \boxed{\quad
       e^{-x}\ \ll\
          \frac{M_{xy}}{m^2}(1+x)
                      [\log K+(1+x)L]^2 .\quad}                 \tag{S1}
\]
此处下标 \(x\) 指空间坐标，独立变量 \(x\) 指无量纲能量。隐常数绝对。可在任一非零坐标上作同样估计。与 (B1) 相比，这里左端是输入热时长上的目标权。

* 若 \(K\le m^\rho,\ 1\le\rho<2\)，全部非零动量能级满足
  \[
        E_i/m\ \ge\ (2-\rho)L-5\log L-O(1).                     \tag{S2}
  \]
  这给出 (70) 中任意 \(c_\rho<2-\rho\)，起效阈值可依赖 \(c_\rho,\rho\)。并未主张系数最优。
* 若 \(K\le m^B\) 对某个固定 \(B\)，\(M\le m^2/L^{2+\delta}\) 且固定 \(\delta>0\)，则非零动量能级满足
  \[
        E_i/m\ \ge\ \delta\log L-3\log\log L-O_{B,\delta}(1).
  \]
  证明时可先限 \(x\le\delta\log L\)，超过此数的项已满足结论。
* 若 \(\log K\le m^\delta,\ 0<\delta<1\)，且 \(M\le m^\rho,\ 0\le\rho<2-2\delta\)，则
  \[
        E_i/m\ \ge\ (2-2\delta-\rho)L-\log L-O_\delta(1).
  \]
  这里仍有对非零动量热权的独立条件。以上三式均从 (S1) 取对数得到，\(x>2L\) 的项自动满足。

## 一、先用一批素数得到精确水平面的上端

固定目标能量 \(x\)，取
\[
 r=\frac1{10(1+x)},\qquad B_r=\log K+L/r.
\]
于是 \(1/(30L)\le r\le1/10\)。在
\[
                  \frac m2e^{-4r}\le p\le\frac m2e^{-2r}
\]
取奇素数。由[素数窗口 (P1)](PRIMES.md) 这些素数对数之和至少 \(c mr\)，其中 \(c>0\) 绝对。取 \(u=1/(2p)\) 作为 [SHEAR](SHEAR.md) 的第一只普通盒时长。此时 \(e^{2r}\le mu\le e^{4r}\)。这批素数只用来估计精确水平面，暂不读目标所在模线。

写 \(A_i,H_i,\tau,\lambda,I,J,Q_0\) 如 [SHEAR 第一节](SHEAR.md) 与 [ACTIVE 第一节](ACTIVE.md)。本节使用新的 \(p,u\)，不再使用 (A4) 中的常数 3。因为
\[
       2\lambda mu\ \ge\ \left(1-\frac1{m-1}\right)e^{2r}
                    \ge 1+r
\]
且 \(u B(\tau)=O((\log K)/m)\)，故
\[
 A_i,H_i\le2 e^{-(1+r) E_i/m},\qquad
 \sum_{i\in J}(H_i-A_i)_+\ll M_{xy}\frac{\log K+1/r}{m}.
\]
第二式仍由 \(\log(H_i/A_i)\le2u B(\tau)+uE_i/(m-1)\)，这次用 \(s e^{-rs}\le1/r\) 支付导数项。

只保留 \(E_i\le8mL/r\)，\(J\) 中窗外两表的热权之和至多 \(4M_{xy} m^{-8}\)。由 [SLICE (D1)](SLICE.md)，所有窗内的坐标满足
\[
                    \log(2+|n_{i,b}|)\le C_0 B_r.
\]
这里 \(8L/r\le240 L^2\)，且 \(\log K\le m/L^2\le m/1024\) 对充分大 \(m\) 成立。用 \(\log p\) 权平均，每个非零坐标的整除概率为 \(O(B_r/(m r))\)。共同参考权是 \(2e^{-E_i/m}\)。可固定一枚 \(p\) 使
\[
      \sum_{b=x,y}(A+H)(n_b\ne0,\ p\mid n_b)
                         \ll M_{xy}\frac{B_r}{m r}=:\varepsilon_r .
\]
这个误差也上控 \(J\) 上的正部及 (B6) 的右端。于是 (B6)–(B8) 给所有有理 \(h\) 的
\[
         D(2h)\le D(h)+O(\varepsilon_r).
\]
取 \(k=\lceil (C_0 B_r+2L)/\log2\rceil\) 步，窗内 \(|n_x|/2^k\le m^{-2}\)，窗外前已计入。故
\[
        \sup_{h\in[0,1]\cap\mathbb Q}D(h)
                         \ll M_{xy}\frac{B_r^2}{m r}.
\]
在 \(h=l/a,\ 0\le l<a\) 平均再令整数 \(a\to\infty\)。每个固定非零整数 \(n_x\) 最终不被 \(a\) 整除，可用绝对可和性取限。去掉非负首指数，得
\[
       W_1(u;\ n_y=0,\ n_x\ne0)\ll M_{xy}\frac{B_r^2}{m r}.       \tag{S3}
\]
只在这里对全部有理角使用一个已经固定的 \(p\)。若先把角限于分母 \(p\)，(S3) 就只控制模 \(p\) 的部分。

## 二、另取接近 \(m\) 的素数读目标模线

现在用
\[
                 m e^{-8r}\le q\le m e^{-6r}.
\]
其素数对数总和仍至少 \(c mr\)。此时 \(1/q\ge u\) 且 \(m/q\ge1+r\)。因为
\[
             B_r/(m r)\le \frac1{r L^2}+\frac L{m r^2}=o(1)
\]
一致成立，目标 \(n_{i,x}\) 只排除 \(o(1)\) 比例的素数权。沿用第一节的参考权及相同的窗，可取一枚 \(q\nmid n_{i,x}\) 使
\[
 W_1(1/q;\ n_y\ne0,\ q\mid n_y)\ll M_{xy}\frac{B_r}{m r}.
\]
先用 (S3)，再加回这里的别名项。把 [SHEAR 第四节](SHEAR.md) 用于该 \(q\)，并将附加费用写成 \(2M_{xy}/q\)，得到
\[
        \frac q2 e^{-E_i/q}\ll M_{xy}\frac{B_r^2}{m r}.
\]
最后 \(q\asymp m\)，且
\[
       x(m/q-1)\le x(e^{8r}-1)\le 8rx e^{8r}<2 .
\]
替换成原输入的热权至多损失 \(e^2\)，代入 \(r\) 得 (S1)。

这里两批素数各自只选一次。若将第二次读模线的素数强制等于第一次的 \(p\)，则 \(m/p\) 约等于二，会在 \(E_i/m\) 的系数上付出倍数损失。
