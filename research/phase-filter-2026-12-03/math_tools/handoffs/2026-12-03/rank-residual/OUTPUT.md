# 不增加旁观态费用的局域输出检验

固定 [seed7-explore 第 2 至 4 节](../corner-team/seed7-explore.md) 的同一原热圆。P 为物理时长，\(T^s=e^{-sH},\gamma=T^P/Z,\ G=\sqrt\gamma\)，标签 X 权 \(\pi_X\)，真实自伴源 \(A_X\) 宽 w。令
\[
 F_X(v)=\sqrt{\pi_X/Z}\ T^{(v-w)/2} A_X T^{(P-v-w)/2},\quad
 F=[F_X(\tau)]_X,\quad \Gamma=\bigoplus_X\gamma,\quad
 V=F\Gamma^{-1/4}.
\]
逆只在正热谱用，按列先作有限截断。\(V V^*=\sum_i\sqrt{p_i}C_i\)，故 \(\|V\|_4^4=K_A(\tau)=K\)。此处算子范数的下标表示 Schatten 次数。有限 K 使 V 延拓为相应紧算子。 \(\|F\|_2^2=C_A(\tau)=C\)。以下所有半圆插入使用同一反射伴随和原布局。

## 1　复核入端覆盖及一条较软的测试

置 \(L_i=1_{H\le E_i+E}\)，在每个入端取任意正交 \(P_i\le L_i\)。记逐列投影后的矩阵为 D，即 \(D_X|i\rangle=P_i F_X(\tau)|i\rangle\)。其平方质量 \(m=\|D\|_2^2=\sum_i p_i\mathrm{Tr}(P_i C_i)\)。若 \(Y\ge\sqrt{p_i}P_i\) 对每个 i 成立，上游 (17) 正确，因为先在每个正 \(C_i\) 上取迹，再对 \(Y,VV^*\) 用 Cauchy。不能在这一步把 \(P_i C_i P_i\le C_i\) 当作算子序。

有不需要选公共 Y 的读数
\[
 \mathcal B(D)=\|D\Gamma^{1/4}\|_{4/3}^4
       =\big\{\mathrm{Tr}[(D\Gamma^{1/2}D^*)^{2/3}]\big\}^3,\qquad
 m^4\le K\mathcal B(D),\qquad
 \mathcal B(D)\le m^2\,\mathrm{Tr}Y^2 .                                  \tag{5}
\]
因为 \(m=\langle V,D\Gamma^{1/4}\rangle\)，第一项用 Schatten Hölder。第二项分解出 \(Y^{1/2}\)。对每个 i，\(Y\ge\sqrt{p_i}P_i\) 给
\(\| (Y+\delta I)^{-1/2} P_i\|\le p_i^{-1/4}\)，由 \(\delta\downarrow0\) 得值域上的逆平方根界。故
\(\|Y^{-1/2}D\Gamma^{1/4}\|_2\le\sqrt m\)，再用 \(1/(4/3)=1/4+1/2\)。零热权和零像列均不收费。精确像覆盖的最小费用张量上旁观因子后不变，上端取 \(Y\otimes\sqrt{\gamma_S}\)，下端用每个旁观对角块除以 \(\sqrt{p_s}\) 后仍为原可行解，全部块的平方费用至少为其对角块之和。在简并能量处使用乘积基和原投影的逐块复制。

更一般地，令传播目标 B 的矩阵元为 \(F_{li,X}\phi(E_l-E_i)\)，\(\phi\ge0\) 在 \(\omega\le E\) 至少为 \(\kappa>0\)。对任一近似 D 有
\[
 \boxed{\kappa\nu_\tau\{\omega\le E\}
       \le\operatorname{Re}\langle F,B\rangle
       \le\sqrt{C\,\|B-D\|_2^2}+K^{1/4}\mathcal B(D)^{1/4}.}          \tag{6}
\]
无需 D 的输出留在低能窗，不能把右边的 C 随意换成低窗质量。若 \(A_X\mapsto A_X\otimes T_S^w\)，则 \(F,B,D\) 均按自然延拓乘 \(\sqrt{\gamma_S}\)。加权试核乘 \(\gamma_S^{3/4}\)，其 \(4/3\) 次幂迹恰为 1。K、C、残差、\(\mathcal B\) 逐项不变。热谱计数本身可以改变。该结论只适用于真正独立且源在其上只作空传播的因子。

## 2　无需重建核密度的原场实现

在原圆对径片 \(y,x\) 的联合律 \(J=G(y,x)^2\,dy\,dx\) 下取
\[
 D_X(y,x)=G(y,x)\sum_a u_a(y)v_{aX}(x),\qquad
 U=E_\rho\sum_a|u_a|^2,\quad
 S=E_J\sum_{ab}\left|\sum_X v_{aX}(y)\overline{v_{bX}(x)}\right|^2 .
\]
这里 v 已含标签权。则
\[
                        \mathcal B(D)\le U^2 S.                       \tag{7}
\]
把 D 的加权矩阵写为行块 \([M_{u_a}G]_a\) 乘块矩阵 \([M_{v_{aX}}\gamma^{1/4}]_{aX}\)。前者 HS 平方为 U，后者与其伴随之积的第 a,b 块核为 \(G(y,x)\sum_X v_{aX}(y)\overline{v_{bX}(x)}\)。故其四次费用恰为 S。两个算子按 Hölder 相乘。若已作 Gauss 投影，在正交补延零并于完整片坐标分解；物理压缩只会降低该上端。

若 \(\phi(\omega)=\sum_k c_k e^{-ks\omega}\)，则 \(B=\sum_k c_k F(\tau+2ks)\)。各插入须留在同一个开半圆，读入时间距 y 为 \(\tau/2+ks\)。给定 y,x，两个真实互补半圆是独立的条件路径。每半圆各读**全部带符号和**减同一 \(\sum u_av_{aX}\)，第二臂转到相同时间取向并按反射共轭。两臂逐 X 交乘后求和再平均就是 \(\|B-D\|_2^2\)。此处 x,y 必须是同圆对径片，与 [热核残差](RESIDUAL.md) 的独立外片不同。把各时间的残差平方单列相加会漏交叉项。不能把噪声矩阵的逆作为无偏的总体投影。

可用真正有限的多项式。固定 \(s>0,\ E'>E>0\)，在 \(e^{-sE'}<r<e^{-sE}\) 取常数 r。取整数 l 使 \(l/n\to r\) 且 \(n-l\) 为偶数。令
\[
 B_{nl}(z)=\sum_{k=l}^n {n\choose k} z^k(1-z)^{n-k},
 \qquad\phi(\omega)=B_{nl}(e^{-s\omega}).
\]
导数为 \(l{n\choose l}z^{l-1}(1-z)^{n-l}\)，对全部 \(z\ge0\) 非负，故 \(\kappa=B_{nl}(e^{-sE})\to1\)。在 \(\omega\ge E'\) 一致趋零。单项展开系数是 \((-1)^{k-l}{n\choose k}{k-1\choose l-1}\)。负能差也保留。对于 \(z\ge1\)，绝对和用原二项式绝对值控制为 \((2z-1)^n\le z^{2n}\)。自伴词的反向权等于正向权乘 \(e^{-(P-2\tau)\omega}\)，故 \(4ns\le P-2\tau\) 时 \(\|B\|_2^2\le2C\)。这项真矩控制不保证带符号估计的样本方差小。取 \(n=O(\log P)\) 可把合并同次幂后的系数绝对和限制在多项式内。物理步长均按合法格步取整并保留阈值间隔。

沿主线原取极限顺序，若对每个所需词和好宏布局，\(\kappa\) 一致为正，C 有界，残差趋零且 \(U^2S\le P^{b+o(1)}\)，\(b<2j+1\)，则由原 \(K\le P^{-\alpha+o(1)}\)，\(b<\alpha<2j+1\)，给该窗质量消失。去导数、消零原子与逐相传递仍用原前提。只有一个固定裸词的样本不能覆盖所有相或所有局域源。

## 3　费用过大时的提前排除

设 L 为标签总数，\(J\) 关于对径反射正。置 \(V_0=E_\rho\sum_{aX}|v_{aX}|^2\)。展开 S 后对每个矩阵元 \(W_{XY}=\sum_a v_{aX}\bar v_{aY}\) 用对径相关不小于均值平方，得
\(S\ge\|E_\rho W\|_{HS}^2\ge V_0^2/L\)。
若 \(B=F(u)\) 且 \(\|B\|^2=C\)，定义 \(\xi=\|D\|^2/(UV_0)\)（分母正时）。当 \(K\ge L\xi^2 C^2\)，(7) 的通用费用至少 \(\sqrt C\|D\|\)，由反三角 (6) 不可能优于 D=0。若 \(\sum_a|u_a(y)|^2\) 恒定，则 \(\xi\le1\)。该条件只排除这个计费方式。后页的实测只验其中一个方向族，未证整个向量族被排除。
