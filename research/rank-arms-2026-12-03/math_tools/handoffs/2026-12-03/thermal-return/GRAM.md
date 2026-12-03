# 一张原热圆上的四词与热端总动量

本文给出一项条件质量下界。它在同一空间保留热迹的比值，允许低能态的总重数超过任何体积幂。以下均为纸面证明。格点估计沿用原构造的一致分离矩，质量论证仍需一项可独立检验的有符号压力上端和一个动量条件。

## 1　原格假设与正向结论

选定[原周期格族](../../../../scalar/mixed_paired_schedule.md)和原提取。P 为物理边长，\(N=P/a\) 是原立方的偶数格边。以某固定单位写 \(L=1+P\)。同一裸耦合、同一完整空间及全部物理扇区用正转移 T，\(Z_q=\operatorname{Tr}T^q,\ \gamma_q=T^q/Z_q\)。取 \(t=2m,\ at/\log L\to C>0\)（先细化后扩盒）。令
\[
 X=\frac{Z_t Z_{2N-t}}{Z_N^2}
   =\sum_i\frac{\gamma_N(i)^2}{\gamma_t(i)}\ge1.                    \tag{1}
\]
在正谱上用能量和平移共同本征基，固定粗物理网距 1 的空间平移子群为 \(\mathcal G=(\mathbb Z/P)^3\)。设有一组字符 \(\mathcal A\) 满足
\[
 \Pr_{\gamma_N}(\chi_i\notin\mathcal A)=o(1),\qquad
 |\mathcal A|X\le L^{b+o(1)},\quad b<3.                              \tag{2}
\]
则原混合测度支撑内每一指定相的局域物理谱隙满足
\[
                       \Delta\ \ge\ (3-b)/C.                          \tag{3}
\]
以下也给出弱于 (2) 的联合条件。所有小量按原先后限序理解，允许保留同样分离配对极限的进一步提取。字符数只数热端总动量的粗标签。每个标签内可以有无穷多个能级。特别地，非零粗动量的总概率趋零时可取一个标签，没有要求这项概率按指数衰减。

## 2　同字符的 Hilbert–Schmidt 平方和

取固定正时间局域词，施加每一空间轴八阶固定物理步长的有限差。其格点实现记作 \(A_x\)，x 为粗空间平移。A 是总宽 r 步的带核，包含两端正物理空弧，各插入留固定物理分离，\(ar\) 有界。所有项用同宽，时间反射为伴随。定义
\[
 R_c=Z_N^{-1/2}\operatorname{avg}_{x\in\mathcal B}
   A_x\Pi_c T^{N/2-2r} A_x^*,\qquad
 \mathcal B=\{0,\ldots,\lfloor P/32\rfloor-1\}^3 ,
\]
\(\Pi_c\) 是全群 \(\mathcal G\) 的字符投影。对每个固定词及分离有
\[
                    \sum_c\operatorname{Tr}R_c^2\le K L^{-3}.        \tag{4}
\]
确实，令 \(h=N/2-2r\)，\(B=A_y^*A_x\)。左端恰为
\[
 Z_N^{-1}\mathbb E_{x,y}\sum_{i,l}
 (\lambda_i\lambda_l)^h |B_{il}|^2 {\bf1}_{\chi_i=\chi_l}.
\]
把指示量换为更大的 \(|\mathbb E_{w\in\mathcal B}(\chi_i\overline{\chi_l})(w)|^2\)。它在零频为一，处处非负。展开 w 与独立 w' 的差 \(z=w-w'\)，得到上端
\[
 Z_N^{-1}\mathbb E_{x,y,z}\operatorname{Tr}
       [T^h U_z B^* U_z^{-1} T^h B].                                \tag{5}
\]
全式非负，不要求逐个 z 非负。四个词宽和空弧恰为 \(4r+2h=N\)。平移后空间位置组成 \(0,u,z,z+u\)，其中 \(u=x-y\)。各个词都包含八阶差。不同词间总有正的物理时间间隔，即使空间重合也允许使用原分离矩。

对第 j 轴令 \(d_j=\min(|u_j|,|z_j|,|z_j+u_j|)\)，\(R=\max_j d_j\)。沿取到最大值的轴，0 处的词与其余所有词相隔至少 R 减固定宽度。全部支撑在小于四分之一圆内。用[夹在多个词中间的平移差估计](../../../../scalar/thermal_multicluster_rank.md)得 (5) 内归一后的四点函数绝对值至多 \(K'(1+R)^{-4}\)。简述其依据。沿切口将该词平移写成含该词的前缀平移与不含该词的前缀逆平移之积。八阶差的每一项至少有一次四阶前缀差，其余作有限平移。若某前缀为空或为全体，对应差为零。该切口两侧正转移的谱展开给四阶因子，由两空弧各借不超过短弧的四分之一可上控为常数乘 \((1+R)^{-4}\) 和两项重分配后的正反射范数。沿空弧的对数凸性及固定正分离矩一致控制它们。R 有界时直接展开。此步保留了原热圆，不需要给斜切口或另一个周期假定场界。

写 \(M=\lfloor P/32\rfloor\)。每轴上 u、z 独立，u、z、u+z 的最大点质量均至多 \(1/M\)。三轴独立，联合上界给
\[
 \Pr(R\le j)\le\min(1,[3(2j+1)/M]^3).
\]
分层求和 \(E(1+R)^{-4}\le
 M^{-3}\sum_{j\ge0}27(2j+1)^3[(j+1)^{-4}-(j+2)^{-4}]\le1728M^{-3}\)。
这证明 (4)。只在平均各平移之后取绝对值。将两个粗平移写成一个或用全群平均后直接沿短弧切割，都会缺少上述某个条件。

## 3　同频率投影内不数能级

令 \(E_j=-a^{-1}\log(\lambda_j/\lambda_0)\)，\(\omega=E_j-E_i\)，\(i\) 是外热端。热配对的正测度为
\[
 \nu(i,j)=Z_N^{-1}\lambda_i^{N-2r}|(A_0)_{ji}|^2.
\]
归一 \(\lambda_0\) 时 A 也按宽度 r 同步归一。任意外端事件 D 都有
\[
 \nu(D\times{\rm all})\le
 \sqrt{\gamma_N(D)}\,\big[Z_N^{-1}\operatorname{Tr}
 T^{N-4r}(A_0^*A_0)^2\big]^{1/2}\le K_0\sqrt{\gamma_N(D)} .          \tag{6}
\]
这是对角 Cauchy–Schwarz 和原分离四词。用 \(\|T^m/\sqrt{Z_t}\|_{\rm HS}=1\) 对 (4) 做配对，得
\[
 b_c=\frac{\operatorname{Tr}(T^m R_c)}{\sqrt{Z_t}}
  =\sum_{i:\chi_i=c,j}\nu(i,j)e^{-am\omega}
       \sqrt{\gamma_t(i)/\gamma_N(i)},\qquad
 \sum_c b_c^2\le K L^{-3}.                                          \tag{7}
\]
对角热权使 x 平均完全消失。选任意各标签预算 \(d_c\ge0\)，令
\(D=\{i:\gamma_N(i)/\gamma_t(i)>d_{\chi_i}\}\)。对任意能差上端 E，(6)、(7) 给出
\[
 \boxed{\nu(\omega\le E)
    \le K_0\sqrt{\gamma_N(D)}
       +e^{am E}\sqrt{K L^{-3}\sum_c d_c}.}                          \tag{8}
\]
这是较弱的充分条件。只需例外热权趋零、\(\sum d_c\le L^{b+o(1)}\)。它允许热端和能差端都远离真空。为从 (2) 推出它，取 \(\mathcal A\) 内 \(d_c=X\log L\)，外部为零，Markov 用 (1) 至多多丢 \(1/\log L\)。

还有同时估算全部标签的版本。设 \(w_c(q)=\operatorname{Tr}(\Pi_c\gamma_q)\)，\(x_c=Xw_c(2N-t)\)。则 \(x_c=\sum_{\chi_i=c}\gamma_N(i)^2/\gamma_t(i)\)。令 \(B=(\sum_c\sqrt{x_c})^2\)，取
\(d_c=(\log L)\sqrt{x_c}\sum_j\sqrt{x_j}\)，得 \(\gamma_N(D)\le1/\log L,\ \sum d_c=B\log L\)。可先删去原圆任意 \(o(1)\) 权的标签。相应目标为 \(B\le L^{b+o(1)}\)。即使热端最大能级权极小，也没有引入它的倒数。

## 4　传到全部原相

当 \(CE<3-b\)，(8) 的两项都趋零。为看清负能差，固定初始分离，在原带核中央将两份反射词间的空弧增加 l 步，同时外部空弧缩短 l 步。新读数为 \(\int e^{-al\omega}d\nu\)。低于 E 的部分用 Cauchy–Schwarz 上控为 \(\sqrt{\nu(\omega\le E)\int e^{-2al\omega}d\nu}\)，第二因子用另一个固定正分离控制。余部至多 \(e^{-alE}\nu(1)\)。先在固定物理间隔做格距与体积极限，再让 \(E\uparrow(3-b)/C\)，得到混合谱的共同指数。

固定空间差的乘子仅在可数个动量平面为零。逐相正能空间上这些平面无非真空谱权，见[谱滤波与稠密性](../../../../scalar/phase_ir_transfer.md)。亦可遍取足够小的物理步长。混合正测度及[支撑连续性](../../../../scalar/phase_support.md)排除各指定相的同一个开窗，再由[局域词稠密性](../../../../scalar/local_word_density.md)得到 (3)。这里并未从浓度或先验假定一个真空概率下端。

**原件。** 同一格族的[周期与整除](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L60-L85)、[逐配置平移](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L70-L74)、[一致分离矩](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)及[构造实例](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L57-L64)。这些上游命题给所用的一致场矩等输入，不含新式 (4)、(8) 或本稿所需的热压估计。
