# 只知长格带边缘的全变差逼近时怎样缩短一轴

本页推广 [DIAGONAL](DIAGONAL.md) 的下端。它用于连续缩短不同方向。前一步的结论是一个全变差上端，不能直接把它代入下一步的对角密度。以下改用有有限范数的检验，对任意预先固定的整数 \(k\ge2\) 都适用。

## 1　设定与目标

固定长矩形倍率 \((kd,\mathbf a)\)，短矩形倍率 \((d,\mathbf a)\)，实际原格的时间为 \(Rkd,Rd\)。取 \(dn/2\) 为整数。\(n=R d_m\) 是原方格的中间格数。真实长矩形上，由相同的局部核产生 \(m\) 层。在 \(m\) 格每隔 \(dn\) 取一条相同带，恰有 \(k\) 条，带宽沿 [RECTANGULAR §3](RECTANGULAR.md)。设真实带联合密度 \(p\) 与
\[
             p_0(y_1,\ldots,y_k)
                 =\frac{\prod_{i\bmod k}U_d(y_i,y_{i+1})}{Z_{kd}}
\]
的 \(L^1\) 差趋零。此处简写 \(Z_v=Z_{(v,\mathbf a)}\) 为辅助积分。本页为每个固定 \(h\) 取充分大的 \(N\)，再令 \(h\to\infty\)。设同一横形状的原格真空归一迹为 \(Z^{\rm raw}(s)\)，且
\[
 \log Z^{\rm raw}(Rd/2)\le C_{d,\mathbf a}(1+\log h)^P
\]
对一固定 \(P\) 成立，\(A>P+20\)。将证
\[
 \boxed{\displaystyle
   \frac{Z^{\rm raw}(Rd)}{Z^{\rm raw}(Rkd)^{1/k}}
                 \ \ge\ (1-o(1))\,\frac{Z_d}{Z_{kd}^{1/k}} .
       }                                                            \tag{E7}
\]
本页无须长矩形上的 RG 表，也不需要其在所有重复场上的输出密度接近 \(p_0\)。

## 2　原格上的一般检验

记 \(s=Rd\)。按 [DIAGONAL §1–2](DIAGONAL.md) 取长为 \(a\le(\log h)^{8-A+o(1)}\) 的原格路径段，给定段上的核密度 \(b(y|w)\)，设
\[
         C_y=Q_{s-a}^{1/2}T_0^\dagger M_y T_1 Q_{s-a}^{1/2},
                     \qquad f(y)=\|C_y\|_1 .
\]
由该文的 Hilbert–Schmidt Cauchy，
\(\int f\le Z^{\rm raw}(s-a)=(1+o(1))Z^{\rm raw}(s)\)。
最后一式用时间凸性和上述半时长上端。对不必相同的带值，沿整圈逐段相乘和 Schatten Hölder 得
\[
         p(y_1,\ldots,y_k) Z^{\rm raw}(ks)
                =\operatorname{Tr}(C_{y_1}\cdots C_{y_k})
                          \le \prod_i f(y_i).                      \tag{E8}
\]

设 \(\mu\) 是带变量 \(y_1,\ldots,y_k\) 的一个联合概率密度，具有相同边缘 \(m(y)\)。允许取子密度 \(\mu_*\le\mu\)，定义
\[
              \mathcal T=\mu_*/\prod_i m(y_i)^{1/k},
\]
零分母处取零。由 (E8)，在 \(\mu\) 上用 Hölder，
\[
     \int\mathcal T p^{1/k}
           \le (1+o(1))\, Z^{\rm raw}(s)/Z^{\rm raw}(ks)^{1/k}.    \tag{E9}
\]
确实 \(\int \mu\prod_i (f/m)(y_i)^{1/k}\le\int f\)。

写 \(M=\exp L(X)\)。由 (E3)，\(Z_d/Z_{kd}^{1/k}\asymp M^{1-1/k}\)。以下对任意固定 \(\delta>0\) 构造检验使
\[
 \|\mathcal T\|_{k/(k-1)}\le C_{\delta}M^{1-1/k},\qquad
 \int\mathcal T p_0^{1/k}\ge(1-C_k\delta)\, Z_d/Z_{kd}^{1/k}.       \tag{E10}
\]
这就足够，因为
\(\|p^{1/k}-p_0^{1/k}\|_k^k\le\|p-p_0\|_1=o(1)\)。
先取细化、小盒极限，再令 \(\delta\downarrow0\)。

## 3　一个同时控制对角值和邻近点的 Gram 核

令 \(B_*=B_{\mathbf a,n}\)，沿 (E5) 定义 \(T_u=e^{-uB_*}\sqrt{U_u(y,z)U_u(z,y)}\)。置
\[
       v(y)^2=U_d(y,y)/Z_d,\qquad v\ge0,\qquad \int v^2=1 .
\]
由 \(U_{d/2}U_{d/2}=U_d\) 和 Cauchy，
\[
   T_{d/2}^2(y,y)=e^{-dB_*}Z_d\,v(y)^2,\qquad
              0\le T_{d/2}^2(y,z)\le T_d(y,z).
\]
在 \(v>0\) 上写
\[
       c(y,z)=\frac{T_{d/2}^2(y,z)}
                       {e^{-dB_*}Z_d\,v(y)v(z)} .
\]
这是单位向量 \(T_{d/2}(y,\cdot)/\|T_{d/2}(y,\cdot)\|_2\) 间的 Gram 核，\(0\le c\le1\)。

取充分小的固定 \(\eta>0\)，向整格取整，实际记为 \(\eta_n\to\eta\)，下式算子中的 \(\eta\) 用此值。由 (E6)，
\[
 \begin{split}
 I&=\langle v,T_\eta v\rangle\le1+o(1),\\
 J&=\int v(y)T_\eta(y,z)v(z)c(y,z)\,dy\,dz\\
   &=\frac{\operatorname{Tr}(T_\eta T_{d/2}^2)}{e^{-dB_*}Z_d}
     =(1+o(1))\,\frac{e^{-\eta_n B_*}Z_{d+\eta_n}}{Z_d}
       \ \longrightarrow\ \exp[f_{\mathbf a}(d+\eta)-f_{\mathbf a}(d)] .
 \end{split}                                                        \tag{E11}
\]
因 \(J\le I\)，令 \(\eta\downarrow0\) 后两者均趋一。另有
\(\|T_\eta v-v\|_2^2\le(1+o(1))^2+1-2I\)，也趋零。这里的 \(\eta\) 只用于构造检验，未改动原格热时长。

## 4　具有共同边缘的路径检验

取对称概率密度及其边缘
\[
          \nu(y,z)=I^{-1}v(y)T_\eta(y,z)v(z),\qquad
             m(y)=I^{-1}v(y)(T_\eta v)(y).
\]
由 (E11)，在上述先后次序下 \(\|m-v^2\|_1\to0\)，
\(\mathbb E_\nu(1-c)=1-J/I\to0\)。以 \(\nu/m\) 为转移核，从 \(m\) 出发走 \(k-1\) 步得到 \(\mu\)。这是一条可逆的稳态路径，故全序反转不变。任意相邻对的律是 \(\nu\)。由单位向量间的三角不等式，
\[
         1-c(y_k,y_1)
              \le(k-1)\sum_{i=1}^{k-1}[1-c(y_i,y_{i+1})].
\]
给定 \(0<\delta<1/4\)，先取 \(\eta\) 足够小，再取 \(h\) 充分大，使在 \(\mu\) 下，除去质量 \(\le\delta\) 后同时有
\[
       |m(y_i)/v(y_i)^2-1|\le\delta ,
               \qquad c(y_i,y_{i+1})\ge1-\delta
                                      \quad(i\bmod k).              \tag{E12}
\]
第一项用 \(\int m|1-v^2/m|\le\|m-v^2\|_1\) 在 \(m>0\) 上的形式，第二项用 Markov 和上述期望。零边缘点无关。

还需限制密度。相邻对在 (E12) 的两端好集上有
\[
   \int_{\rm 好集}\frac{\nu(y,z)^2}{m(y)m(z)}\,dy\,dz
                       \le C\|T_\eta\|_2^2\le C_\eta M .
\]
故对足够大的固定 \(C_{\eta,\delta,k}\)，可再去掉 \(\mu\) 质量 \(\le\delta\)，使全部相邻对满足
\(\nu(y_i,y_{i+1})/[m(y_i)m(y_{i+1})]\le C_{\eta,\delta,k}M\)。
这里相邻对只取路径的 \(k-1\) 条边。将 \(\mu\) 限制于这些条件及 (E12)，得全序反转不变的子密度 \(\mu_*\)，质量 \(\ge1-2\delta\)。在其支集上
\[
           \mu_*/\prod_i m(y_i)\le (C_{\eta,\delta,k}M)^{k-1}.
\]
因此
\[
     \int\mathcal T^{k/(k-1)}
       =\int\mu_*(\mu_*/\textstyle\prod_i m(y_i))^{1/(k-1)}
                                       \le C_{\eta,\delta,k}M .
\]
这给 (E10) 第一式，常数在极限前已固定。

最后利用 \(\mathcal T\) 的全序反转不变性，把原积分与反向的平均用几何平均压低。再用第 3 节的逐点核比较，
\[
 \begin{split}
     \int\mathcal T p_0^{1/k}
       &\ge \frac{e^{dB_*}}{Z_{kd}^{1/k}}
                     \int\mathcal T\prod_{i\bmod k}T_d(y_i,y_{i+1})^{1/k}\\
       &\ge\frac{Z_d}{Z_{kd}^{1/k}}\int\mu_*
              \prod_{i\bmod k}
                      \left[\frac{v(y_i)^2}{m(y_i)}c(y_i,y_{i+1})\right]^{1/k}.
 \end{split}
\]
由 (E12) 和保留质量即得 (E10) 第二式。结合 (E9) 证 (E7)。此构造只用三条带的固定间隔反向比较，未要求随 \(h\) 变化的无穷多个低频读数同时收敛。

