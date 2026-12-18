# 原指定极限的短圆主项

在 [SCALING](SCALING.md)、[UV](UV.md) 及所引前轮纸面输入下，固定十月原指定紧矩阵群 \(G.\mathrm{Simple}\)，\(D=\dim_{\mathbb R}G\)。以概率 Haar、同一裸参数减全无限密度，得到
\[
 \boxed{\displaystyle
       \lim_{t\downarrow0}t^4p_0(t)=\frac{D\pi^2}{45}.}              \tag{I10}
\]
由 (R1)，对任意 \(h,t\) 满足 \(t e^{-h/c_G}\to0\)，\(t^4p_h(t)\) 也趋于同一值。这里采用原单位热时，保留原 Gauss 投影与重数。

[BOSON](BOSON.md) 已给出下界。以下给配套上界。证明需要先在每个固定物理形状取原连续极限，随后取短时极限。没有对裸参数固定而格时长有限的格作连续值断言。

## 1　选取可整除的短周期

固定一个原 \(p,\ R=R_p\)，并沿 [UV §2](UV.md) 记 \(a_p\)。对任意 \(t\downarrow0\) 置
\[
   h_0=a_p+c_G\log(R/t),\qquad
   k=d_v,\quad v=\min\{i:d_i\ge(\log h_0)^{1/2}\},\qquad
   h=h_0-c_G\log k .
\]
由 (U3)，\(h\sim h_0\)，\(k=(\log h)^{1/2+o(1)}\)。按 [SUFFIX](SUFFIX.md) 取 \(m\)，固定 \(A\) 满足 [WIRING §1](WIRING.md) 中 \(B=1/2\) 的要求。则 \(v<m\)，故 \(k\mid d_m\)，且 \(k^3\gg\log h\)。令
\[
                   s=R/k,\qquad X=R e^{-(h-a_p)/c_G}=kt .
\]
所有时间切点 \(s/4,s/2,s,R\) 都与第 \(m\) 层及更细原格对齐。取同裸 \(B_{N,p}+h\) 及同横格 \(n_N^3\)。记 \(S_N(u)\) 为时长 \(u\) 的最高特征值归一对数迹。先固定 \(t,h,k\)，令 \(N\to\infty\)。由 (R1) 及固定原盒修正，
\[
       S_N(R)\to S(X;X^3),\quad
       S_N(s)\to S(t;X^3),\quad
       S_N(s/2)\to S(t/2;X^3).
\]
因此由 (U7)，对每个充分小 \(t\)，在一切足够大的 \(N\ge j(h)\) 上
\[
             0\le S_N(s/2)\le C(\log h+k^3),\qquad
             0\le S_N(R)\le C\log h.                            \tag{I11}
\]
此处允许 \(N\) 的下限依赖 \(t\)。局部异常概率的转移只需 (I11) 的右端为 \(\log h\) 的某个固定幂。

## 2　将局部异常从长圈转至短圈

取任意长度 \(s/4\) 的原格路径段，在其中插入 \(0\le f\le1\)。允许 \(f\) 读两端空间片、内部全部空间边和时间边，也可事先对局部独立种子求条件期望。以 \(K_u\) 为原最高特征值归一转移幂，\(A_f\) 为段插入算子，包括两端各半空间价。逐点有 \(0\le A_f(x,y)\le K_{s/4}(x,y)\)。令 \(\Pr_R(f),\Pr_s(f)\) 表示长短圈期望。则
\[
 \begin{split}
 \|A_f\|_{4k}^{4k}
   &=\operatorname{Tr}(A_f^\dagger A_f)^{2k}
     \le e^{S_N(R)}\Pr_R(f),\\
 e^{S_N(s)}\Pr_s(f)
   &=\operatorname{Tr}(A_f K_{3s/4})
     \le [e^{S_N(R)}\Pr_R(f)]^{1/(4k)} e^{S_N(s/2)}.                \tag{I12}
 \end{split}
\]
第一行将 \(4k\) 个核首尾相接，保留一份正向插入，其余用点态支配及转移对称性。第二行用 Schatten Hölder，另一范数由迹范数、非负谱和时间单调控制。插入算子只需 Hilbert–Schmidt，因段长正且固定有限格核有界。无须此算子自伴或正定。

现在在真实短圈 Wilson 律上逐层用 \(K_i^s\) 推至 \(m\)。令 \(\mathcal E\) 同 [TORUS](TORUS.md)。则
\[
               \Pr_s\!\left(\mathcal E\cap
                  \bigcap_{m<i\le N} E_i\right)=1-o(1) .          \tag{I13}
\]
给出局部化与求和细节。

* 第 \(i\) 层的一个 (P17) 判据向原格读取的时间半径至多 \(C(J_i+1)/d_{i-1}\)，含树规与生成 \(V\) 的核。不同层的读锥求和用 \(J_{i+1}\le J_i+1,\ L_i\ge3\)。终层单个面则用 \(C(J_m+1)/d_m\)。这些半径均为 \(o(s)\)，一致于所有相关层。第二段的连通集证人另占至多 \(C QD/d_{i-1}=o(s)\)，由 \(d_i>h^{1000}\) 及 \(x_i\asymp h+1+\log d_i\)。所以每一失败均有读数落在长度 \(s/4\) 内的局部证人。用固定个重叠弧覆盖全部可能证人，例如将 \(s\) 均分成 16 份，左端就近取原格切点，各向前取 \(s/4\)。只许读锥整体落在弧内的证人参与该弧检验。
* 每条弧内可将所有该层证人并为一次检验。对用到的独立种子先求条件期望，得 (I12) 的 \(f\)。将弧按原坐标抬到长格，遇到接缝时只加减整数倍 \(s\)，与各层胞均对齐。其上局部公式和全部种子的共同分布相同，因锥在每一层均无自重叠。长格该检验的概率由长格全局同类异常概率支配。这里没有把固定小概率事件代进全场密度比。
* 由 [BANDS §2](BANDS.md) 的指定胞估计，第一段长格异常概率 \(\le n_i^4 e^{-M_i}\)，其中 \(M_i=\exp[(\log\log x_i)^2]\)。第二段按 [CELLS §3](../../2026-12-12/physical-rg83/CELLS.md) 的连通集编码，加选其中 \(\lceil Q/k\rceil\) 个坏胞，得长格概率至多
\[
      n_i^4(2D+1)^{8Q}2^Q e^{-M_i Q/k}
                        \le e^{-M_i Q/(2k)} .
\]
这里 \(D=\lceil x_i^{60}\rceil\) 为连边距离，与群维数无关，且 \(M_i/k\gg\log x_i\)。终层由 [SLICE (L1)](SLICE.md) 的证明有长格概率 \(\le e^{-c n_m^{10}/(2+\log b_m)}\)，因该指数压过 \(C n_m^4\log h\)。
* 将三式代入 (I12)，用 (I11) 和 \(S_N(s)\ge0\)。第一段有 \(O(\log h)\) 层，各层转移后仍至多 \(C e^{-M_i/(8k)}\)。第二段转移后至多 \(C e^{-c x_i^2}\)，用 \(x_i\) 每步至少增长 \(c_G\log3\) 求和。终层同样趋零。故 (I13) 的误差与 \(N\) 的上限无关。

## 3　望远镜比较与主项

在最细格直接重复 Wilson 作用，有
\[
          \int r_N=\frac{Z_N(s)}{Z_N(R)^{1/k}}
                 =\exp[S_N(s)-S_N(R)/k] .                         \tag{I14}
\]
这里 \(Z_N\) 为原概率 Haar 配分函数，同一横格同一裸参数的真空特征值幂精确消去。\(r_N/\int r_N\) 正是真实短圈原场密度。故把 (I13) 的全部指示函数乘进 \(r_N\prod_{i>m}K_i^s\) 并积分，给 (I14) 乘 \(1-o(1)\)。从 \(i=N\) 逐层往下用 [WIRING (I2)](WIRING.md) 的逐点上端，得
\[
 \exp[S_N(s)-S_N(R)/k]\,(1-o(1))
        \le e^{\sum_i\eta_i}\int_{\mathcal E}r_m .
\]
各层损失按相同层数估计求和为 \(o(1)\)。代入 [TORUS (I6)](TORUS.md)，令 \(N\to\infty\)，用 \(k^3\gg\log h\) 及 (I11)，
\[
             S(t;X^3)\le (D\pi^2/45+o(1))\,k^3 .                  \tag{I15}
\]
由每轴压强单调、(P2) 和 (U6)，
\[
     t^4 p_0(t)\le t^4P_0(t,X,X,X)
          =k^{-3}S(t;X^3)+t^4 P_0(\infty,X,X,X)
          \le D\pi^2/45+o(1)+C k^{-4}.
\]
结合 [BOSON (F1)](BOSON.md) 得 (I10)。

## 4　有限横周期和热熵

令短时 \(t\downarrow0\)，\(L_i\ge t\)，\(V=\prod_iL_i\)。若 \(\min_i L_i/t\to\infty\) 且 \(t^3 L_0(t)/V\to0\)，则
\[
 \frac{t^3}{V} S(t;\mathbf L)\to D\pi^2/45,\qquad
 \frac{t^3}{V} H(t;\mathbf L)\to 4D\pi^2/45 .                       \tag{I16}
\]
若仅有 \(\min_iL_i/t\to\infty\)，压强 \(t^4P_0\) 在至少一横轴无限时仍趋于 \(D\pi^2/45\)。

证明。任一横轴 \(L\) 放开，其压强差在有另一无限轴时由 [PRESSURE (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 及 (U6) 至多 \(C/(L^2t^2)\)。有限横周期先放开一根最长的 \(M\)，其差乘 \(t^4\) 为 \((t^3/V) S(M;t,L',L'')\)。由时间单调，先把 \(M\) 降至 \(t\)，再用 (U7)，费用至多 \(t^3 L_0(t)/V+C t/M\)。因此 \(t^4P_0\) 趋于主项。由 (U6)，减去 \(t^4P_0(\infty,\mathbf L)\) 亦不改极限。最后对固定 \(\lambda>0\) 同理有
\(\frac{t^3}{V} S(\lambda t;\mathbf L)\to (D\pi^2/45)\lambda^{-3}\)。
时间凸性及 \(H=S-t\partial_t S\) 用左右差商给第二式。特别对每个固定有限正横形状，两个结论都成立。

本页不涉及冷尾的指数衰减、真空唯一性或质量隙。


## 5　更短的独立路线

只为得到 (I10)，可以绕开 [UV](UV.md)、[BOSON](BOSON.md) 和四圈图的精确质量。除 [SCALING](SCALING.md) 及其来源，只需 [第 90 轮 FOUR (Q1')](../physical-infra90/FOUR.md) 在零位移的结论或 [SEAM (Z1)](SEAM.md)，再用本轮的 [WIRING](WIRING.md)、[DIAGONAL](DIAGONAL.md)、[TORUS](TORUS.md)。具体如下。

记 (Q1') 的指数为 \(P\)。将第 1 节的 \(1/2\) 指数改为固定 \(B_0>P+2\)，即
\(k=d_v=(\log h)^{B_0+o(1)}\)。按 DIAGONAL 用 \(B=B_0+1\)，选 \(A\) 充分大。第 2–3 节的局部概率转移仅使用 (J5) 而不用 (U7)。由 (J1)、(J6)，先固定 \(t\) 令 \(N\to\infty\)，再缩短 \(t\)，得到
\[
                k^{-3} S(t;X^3)\ \longrightarrow\ D\pi^2/45 .       \tag{J7}
\]
其中长圈对数迹除 \(k^4\) 及 \(O(\log h)/k^3\) 都趋零。用 (P2) 及 (Q1')，
\(t^4P_0(t,X,X,X)-k^{-3}S(t;X^3)\le C k^{-4}(1+\log h)^P\)。
再将第一根 \(X\) 放开，压强差乘 \(t^4\) 为
\[
      k^{-3} S(X;t,X,X)\le k^{-3} S(t;t,X,X)
                      \le C k^{-1}(1+\log h)^P .
\]
最后一步用 (P2) 及 (Q1')。已有一根无限边，余下两根各用 [PRESSURE (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 和 (Q1')，费用各至多 \(C k^{-2}(1+\log h)^P\)。均趋零。故单凭 (J7) 亦证 (I10)。两条路线使用同一裸尺度律和相同的短格上端，短格下端的来源不同。

