# 周期 Wilson 曲率在介观能带中的谱权

在四维 Wilson 长方周期格上，每个周期至少为 \(\beta^{1/20}\)，奇偶任意。\(G\) 为固定紧连通矩阵 Lie 群，\(g=\dim G>0\)，\(\rho\) 是固定忠实酉表示。令 \(Y_p=\beta(1-\operatorname{ReTr}\rho(U_p)/\dim\rho)\)。在同一个空间点，对接触该点的 12 个空间面取平均。探针 \(O\) 可取 \(e^{-uY_p}\) 的平均（固定 \(u>0\)），也可取裸能 \(Y_p\) 的平均。相应常数为

\[
 A=\frac{g u^2}{6\pi^4(1+u/2)^{g+2}},\qquad
 A_{\rm bare}=\frac{g}{6\pi^4} .
\]

下文统一用 \(A\) 表示所选探针的常数。只测单个指定空间面时，两种系数各乘 3。标准转移的一步是一个细格时间步。令 \(\sigma\) 为下文定义的热正向能级差谱或固定空间真空激发谱，令 \(D_n(E)=nE\)。沿任意整数 \(n\to\infty\)、\(\beta\to\infty\) 且 \(n^8=o(\beta^{1/100})\)，有

\[
 n^8(D_n)_*\sigma\ \xrightarrow{\rm vague}
                  \frac{A}{7!}x^7\,dx\quad\text{于 }[0,\infty),
 \qquad n^8\sigma([0,v/n])\ \longrightarrow\ \frac{A}{8!}v^8 .       \tag{1}
\]

累计量的收敛在每个区间 \(0\le v\le v_1<\infty\) 上一致。故对固定 \(0\le v_0<v_1\)，闭能带 \([v_0/n,v_1/n]\) 的权乘 \(n^8\) 趋于 \(A(v_1^8-v_0^8)/8!\)。按绝对能量合并、总质量等于等时方差的完整热谱也满足相同极限。\(E\) 在这里以逆格步计。[真实整数时距的二点输入](equilibrium_curvature.md) · [任意奇偶周期的裸能尾界](plaquette_spreading.md)

## 热圆上的等能块与反向传播

令 \(T\) 为有限空间规范不变态上的 Wilson 正转移，\(N\) 为时间周期，\(Z_N=\operatorname{Tr}T^N\)。将 \(O\) 作为单片自伴乘法，减去该周期的热均值，得 \(F_N=O-Z_N^{-1}\operatorname{Tr}(T^NO)I\)。在 \(T\) 的正本征基上记 \(\lambda_i\) 为本征值。等能的整个块和正向热跃迁分别为

\[
 d_N=Z_N^{-1}\sum_{\lambda_i=\lambda_j}\lambda_i^N|(F_N)_{ij}|^2,
 \qquad \nu_N=Z_N^{-1}\sum_{\lambda_i>\lambda_j}
       \lambda_i^N|(F_N)_{ij}|^2\,\delta_{\log(\lambda_i/\lambda_j)}.
\]

完整有符号能量轴上的热谱在零处质量为 \(d_N\)，正半轴为 \(\nu_N(dE)\)，负半轴的绝对能量测度为 \(e^{-NE}\nu_N(dE)\)。三个分量均为非负测度。\(d_N\) 包括简并能级内部的全部矩阵元。设 \(L(s)=\int e^{-sE}d\nu_N(E)\)。对 \(0\le m\le N\) 的格点整数，周期协方差精确为

\[
 C_N(m)=\frac{\operatorname{Tr}(T^{N-m}F_NT^mF_N)}{Z_N}
             =d_N+L(m)+L(N-m).                                      \tag{2}
\]

有界探针满足迹展开所需的有界性，裸能在每个有限 \(\beta\) 也满足 \(0\le O\le2\beta\)。\(T=M D_\beta M\) 限制在规范不变子空间，中央卷积权 \(e^{-\beta s}\) 的系数非负。对于忠实表示及 \(\beta>0\)，每个不可约分量的卷积系数均严格正。事实上 \(\rho\oplus\bar\rho\) 各张量幂的矩阵系数张成分点的自伴代数，由 Stone–Weierstrass 和 Peter–Weyl，每个不可约表示出现于其中一个张量幂。磁乘法 \(M\) 在固定有限格上可逆，故该空间的转移无零本征态。[逐边正卷积与周期规范积分](plaquette_spreading.md) · [Lüscher 原文](https://doi.org/10.1007/BF01614090)

记 \(\epsilon=\beta^{-1/100}\)、\(R=\lfloor\beta^{1/200}\rfloor\)、\(M_R=\lfloor R/8\rfloor\)。已证明的局部二点比较在 \(0\le m\le M_R\) 上给 \(|C_N(m)-C_{\rm Max}(m)|\le C\epsilon\)，其中 \(C_{\rm Max}(m)\sim A m^{-8}\)，且对所有此类整数有 \(|C_{\rm Max}(m)|\le C(1+m)^{-8}\)。这些常数对四个周期一致。由 (2) 的逐项非负性及 \(M_R^{-8}=O(\beta^{-1/25})\)，

\[
 d_N+L(N-m)\le C_N(M_R)\le C\epsilon
                \quad(0\le m\le N-M_R),\qquad
 d_N+L(N)\le C\epsilon .                                             \tag{3}
\]

因此把热差谱按绝对能量合并所得到的等时测度 \(d_N\delta_0+(1+e^{-NE})\nu_N\)，与 \(\nu_N\) 的总变差范数差至多 \(C\epsilon\)。在 \(n^8\epsilon\to0\) 的尺度上，(1) 对两者有同一归一化。无需关于热态重数或真空占据概率的附加假设。[有限热圆的真实能级差及详细平衡](thermal_transfer.md)

## 固定空间先取无限时间

对每个 \(\beta\) 先固定三个空间周期，令 \(N\to\infty\)。实际群积分核在任意两片之间严格正，\(T\) 紧且保正改善，最大本征值 \(\lambda_0\) 简单，取归一正真空 \(\Omega\)。由于 \(T\) 为迹类，\((T/\lambda_0)^N\) 以迹范数趋于真空投影。令 \(F_0=O-\langle\Omega,O\Omega\rangle I\)，定义

\[
 H_{\rm lat}=-\log(T/\lambda_0),\qquad
 \mu_{\beta,\Lambda_s}(B)=\|\mathbf1_B(H_{\rm lat})F_0\Omega\|^2 .
\]

\(\mu_{\beta,\Lambda_s}(\{0\})=0\)。固定 \(\beta,\Lambda_s,m\) 时，(2) 的原迹给出 \(\lim_{N\to\infty}C_N(m)=\int e^{-mE}\,d\mu_{\beta,\Lambda_s}(E)\)。上节全周期一致的绝对误差随此极限保留。随后才令 \(\beta,n\) 与三个满足尺寸条件的空间周期变化。这个顺序传递原两点估计，无需对不同空间体积先控制达到真空的速度。

## 从整数时距到谱带

令 \(\sigma=\nu_N\) 或 \(\mu_{\beta,\Lambda_s}\)，\(L_\sigma(s)=\int e^{-sE}d\sigma\)。由上述两段，\(m\le M_R\) 时有 \(L_\sigma(m)=C_{\rm Max}(m)+O(\epsilon)\)。在 \(m=\lfloor tn\rfloor,\lceil tn\rceil\) 分别用此界，再由 \(L_\sigma\) 递减性夹得

\[
 n^8 L_\sigma(tn)\longrightarrow A t^{-8},\qquad 0<t<\infty .          \tag{4}
\]

在任何紧区间 \(0<t_0\le t\le t_1<\infty\)，各固定比例的时距最终都位于 \(M_R\) 内。递减性和极限函数连续性使 (4) 在该区间一致。给 \(n^8\sigma(\{E:nE\in dx\})\) 乘 \(e^{-x}\) 并归一化为概率，其 Laplace 变换趋于 \((1+s)^{-8}\)（\(s\ge0\)）。该极限是密度 \(x^7e^{-x}/7!\) 的 Gamma 概率。Laplace 连续性定理给出弱收敛，在任意有界区间解去 \(e^{-x}\) 就得到 (1) 的局部测度极限。极限分布无原子，故在 \([0,v]\) 可取指示函数，包括端点 0。累计函数递增且极限连续，在任意紧区间上的一致性由有限网格逼近得到。[Feller，第十三章 Laplace 变换连续性定理与幂律例](https://mathweb.ucsd.edu/~lni/math257/Tauberian-Theorem.pdf)

谱正性还给所有固定整数 \(j\ge0\) **相同的窗口** \(n^8=o(\beta^{1/100})\)。以 \(\Delta f(m)=f(m+1)-f(m)\) 记前向差，在热圆或真空中均有

\[
 n^{8+j}(-\Delta)^j C(\lfloor tn\rfloor)
       \longrightarrow A(8)_j t^{-8-j},                                \tag{5}
\]

其中 \((8)_j=\Gamma(8+j)/\Gamma(8)\)，对 \(t\) 的正紧区间一致。正向 \(L_\sigma\) 在 (1) 的测度上积分 \([n(1-e^{-x/n})]^j e^{-\lfloor tn\rfloor x/n}\)。该函数在有界 \(x\) 区间上一致趋于 \(x^j e^{-tx}\)，尾部由 (4) 在 \(t_0/4\) 处的界一致控制。\(j\ge1\) 时，热等能项精确消失。反向项绝对值为 \(\int (1-e^{-E})^j e^{-(N-m-j)E}d\nu_N\)，对 \(m=O(n)\) 至多为 \(C_j N^{-j}L((N-m-j)/2)\le C_j N^{-j}\epsilon\)。因此也可在这一共同窗口得到 \(-n\log[D_j(n+1)/D_j(n)]\to8+j\)，这里 \(D_j=(-\Delta)^jC\) 在所取时距最终为正。

## 靠近窗口底边的双边界

在 \(0\le b\le1\) 上，两种测度都满足 \(\sigma([0,b])\le C(b^8+\epsilon)\)。对 \(b>0\) 取 \(m=\min(\lfloor1/b\rfloor,M_R)\)，用 \(\sigma([0,b])\le e^{mb}L_\sigma(m)\) 即得。热谱按绝对能量合并后，由 (3) 满足同一上界。还存在与体积无关的 \(0<r<1\)、\(c,C,K,b_0>0\)，使

\[
 c b^8\le\sigma([rb,b])\le\sigma([0,b])\le C b^8,
       \qquad K\beta^{-1/800}\le b\le b_0 .                            \tag{6}
\]

由两点绝对误差及 Maxwell 渐近，在 \(m\) 足够大且 \(m^8\epsilon\) 小于固定常数时，\(L_\sigma(2m)\ge c_1m^{-8}\)、\(L_\sigma(m)\le C_1m^{-8}\)。取固定大数 \(B\) 使 \(e^{-B}C_1<c_1/2\)，令 \(m=\lceil B/b\rceil\)。取小的 \(b_0\) 和大的 \(K\) 即保证上述条件，且 \(2m\le M_R\)。由 \(\sigma([0,b])\ge L_\sigma(2m)-e^{-mb}L_\sigma(m)\)，得 \(\sigma([0,b])\ge c_2b^8\)。最后在上界 \(\sigma([0,rb])\le C(r^8b^8+\epsilon)\) 中取小的 \(r\) 和大的 \(K\)，得 (6)。

真空情形取 \(b=K\beta^{-1/800}\)，即知有限空间确有与该局部规范不变探针重叠的激发态，其格能在 \([rK\beta^{-1/800},K\beta^{-1/800}]\) 内。固定空间点的标量包含多个空间动量。有限热圆上 (6) 给出有矩阵元的两能级之差，两个能级都可能是激发态。

恢复格距 \(a\) 后，\(E_{\rm phys}=E/a\)。当 \(\beta\asymp\log(1/a)\) 时，(1) 中 \([v_0/n,v_1/n]\) 对 \(v_0>0\) 落在趋于无穷的物理能带，(6) 的底边也满足 \(\beta^{-1/800}/a\to\infty\)。在固定物理能量 \(E_*\) 以下，两种测度的累计权至多 \(C[(aE_*)^8+\beta^{-1/100}]\)；这个估计针对文中归一化的格点探针。将其匹配到构造的重整化场、判定指定纯相的固定物理谱底，还需要另外的红外输入。[原构造的耦合与局域场](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L9-L20) · [固定物理时距和纯相判据](thermal_ratio.md)

单靠这里的绝对误差，可能隐藏任意低的正能谱尾。在正测度上加入 \(\epsilon\,\delta_{h_\beta}\)，其中 \(h_\beta>0\) 任意，所有正向整数时间的相关改变量都至多为 \(\epsilon\)。在热圆中按详细平衡同时加上反向项，所有时距的改变量也仅为 \(2\epsilon\) 以内。这个测度算例刻画了二点输入的分辨率。

## 全部空间平移及宏观欧氏时距的绝对上界

仍令 \(M=M_R=\lfloor R/8\rfloor\)。令 \(F_x=U_x F_N U_x^*\) 为中心化单片探针的空间平移，\(C_N(m,x)=Z_N^{-1}\operatorname{Tr}(T^{N-m}F_NT^m F_x)\)。有限空间平移与 \(T\) 对易，可以取共同本征基，写 \(U_x|i\rangle=e^{ip_i\cdot x}|i\rangle\)。于是每项在时距 \(m\) 的非负权为 \(Z_N^{-1}\lambda_i^{N-m}\lambda_j^m|(F_N)_{ij}|^2\)，空间平移只乘 \(e^{i(p_j-p_i)\cdot x}\)。在 (2) 中每对不等能级的两指数之和关于 \(m\) 凸且在 \(N/2\) 对称。因此对任意空间位移 \(x\) 和整个区间有

\[
 |C_N(m,x)|\le C_N(m,0)\le C_N(M,0)\le C\beta^{-1/100},
              \qquad M\le m\le N-M .                                  \tag{7}
\]

这里可以取远超局域比较半径的时距和空间位移。先让时间周期趋于无穷时，(7) 对所有 \(m\ge M\) 仍成立。该上界对规定尺寸下的整个空间体积一致。

对于整数 \(k\ge1,h\ge1\)，在左右两条时间带各取一次 \(k\) 阶差。令 \(c_j=(-1)^j\binom kj\)，左带的插入位于 \(-jh\)，右带的插入位于 \(m+lh\)，左右空间起点分别为 \(0,x\)。其反射配对为

\[
 G_{k,h}(m,x)=\sum_{j,l=0}^k c_j c_l\, C_N(m+(j+l)h,x).
\]

设 \(b=N-2kh-m\)，两条空弧为 \(m,b\)。对每个 \(\lambda_i>\lambda_j\) 置 \(E=\log(\lambda_i/\lambda_j)\)、\(q=p_j-p_i\)；其在 \(\nu_N\) 中的质量乘上

\[
 (1-e^{-hE})^{2k}\big[e^{-mE}e^{iq\cdot x}+e^{-bE}e^{-iq\cdot x}\big].
\]

前式直接来自 \(\sum_jc_j z^j=(1-z)^k\)，等能块精确消失。当 \(m,b\ge M\) 时，定义 \(\Phi_{k,h}(v)=\sup_{E\ge0}e^{-vE}(1-e^{-hE})^{2k}\)。提取 \(L(M)\le C_N(M,0)\) 给出

\[
 |G_{k,h}(m,x)|\le C_N(M,0)
       [\Phi_{k,h}(m-M)+\Phi_{k,h}(b-M)].                             \tag{8}
\]

\(\Phi_{k,h}(0)=1\)。对 \(v>0\)，在 \(z=e^{-hE}=v/(v+2kh)\) 达到上确界，故

\[
 \Phi_{k,h}(v)=\left(\frac{v}{v+2kh}\right)^{v/h}
                   \left(\frac{2kh}{v+2kh}\right)^{2k}
      \le\min\{1,(2kh/(\mathrm e v))^{2k}\} .
\]

末个上界也可用 \(1-e^{-hE}\le hE\) 后极大化得到。在真空中 (8) 只保留第一条弧。取 \(ah\to\tau>0\)、\(am=t\)、\(aN=P\)，沿 \(\beta\asymp\log(1/a)\) 有 \(aM\to0\)。两条物理空弧为 \(t\) 和 \(P-2kah-t\)，各自扣去 \(aM\) 后超过固定正数时，(8) 依然有效；当某条弧增大时，其贡献额外按该弧长度的 \(-2k\) 次幂受控。[时间带反射配对的原始迹及两条热弧](thermal_spectral.md)

取空间切片涂抹 \(F_f=\sum_x f(x)F_x\)，允许复权与随格距改变的支架。每个矩阵元只多出空间 Fourier 因子，绝对值至多 \(\|f\|_1=\sum_x|f(x)|\)。两端分别用 \(F_f^*,F_g\) 时，(7)、(8) 的右侧乘 \(\|f\|_1\|g\|_1\) 即可。对自配对，令 \(\sigma_f^{\rm abs}\) 为把全部热跃迁按能量差绝对值合并的正测度，真空中取 \(F_f\Omega\) 的激发谱（此时按真空均值中心化）。逐个非负联合权给 \(\sigma_f^{\rm abs}\le \|f\|_1^2\sigma^{\rm abs}\)。特别地，\(E_*\ge0\) 为固定物理能量时，正向部分在 \([0,aE_*]\) 上有 \(e^{-ME}\ge e^{-MaE_*}\)，反向部分的因子 \(e^{-NE}\le e^{-(N-M)E}\)。计入等能块可得

\[
 \sigma_f^{\rm abs}([0,a E_*])\le
       \|f\|_1^2 e^{MaE_*}\,C_N(M,0),                                \tag{9}
\]

真空用对应真空两点函数替换右端。在上述裸耦合轨迹上，若乘法归一系数 \(|Z_\beta|=o(\beta^{1/200})\)，且用到的空间权在 \(\ell^1\) 中一致有界，则 (7)–(9) 乘 \(|Z_\beta|^2\) 后均趋于零。这包括满足 (7) 的固定或增长物理欧氏时距、固定物理能量以下的总谱权，以及两条空弧均满足 (8) 条件的反射时间差。具体地，固定空间先取无限时间后，给任意固定 \(t>0\) 取 \(am\to t\)，有 \(\|e^{-mH_{\rm lat}}Z_\beta F_f\Omega\|^2=|Z_\beta|^2 C_f(2m)\to0\)。由 Cauchy–Schwarz，它和任意范数一致有界态的矩阵元也趋于零。这里使用的是中心化有界面函数或裸面能的格点归一。对实际构造中的非平凡重整化场，其匹配系数、混合项及场词矩阵元仍须独立控制。[重整化场词与实际 Wilson 律的对应](wall_fields.md)
